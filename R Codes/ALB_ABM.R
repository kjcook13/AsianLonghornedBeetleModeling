################################################################################################################
############ Resolve Seeding Column (BeetlesPresent vs BeetlesPresentFirstYear) #################################
################################################################################################################


if (isTRUE(USE_FIRST_YEAR_FLAG) &&
    "BeetlesPresentFirstYear" %in% names(data)) {
  
  cat("USE_FIRST_YEAR_FLAG = TRUE → seeding from 'BeetlesPresentFirstYear'\n")
  
  seed_raw <- data$BeetlesPresentFirstYear
  
} else {
  
  if (isTRUE(USE_FIRST_YEAR_FLAG) &&
      !"BeetlesPresentFirstYear" %in% names(data)) {
    warning("USE_FIRST_YEAR_FLAG = TRUE but 'BeetlesPresentFirstYear' not found; falling back to 'BeetlesPresent'.")
  }
  
  if (!"BeetlesPresent" %in% names(data)) {
    stop("Neither 'BeetlesPresentFirstYear' nor 'BeetlesPresent' found; cannot define Infested.")
  }
  
  cat("Initializing infestation states from 'BeetlesPresent'\n")
  
  seed_raw <- data$BeetlesPresent
}

# Standardize and convert to logical Infested
seed_std <- tolower(trimws(as.character(seed_raw)))
seed_std[is.na(seed_std)] <- "no"

data$Infested       <- seed_std == "yes"
data$Infested_Tick  <- ifelse(data$Infested, 0L, NA_integer_)

# Optional: keep a record of which source was used
data$InfestationSeedSource <- ifelse(
  isTRUE(USE_FIRST_YEAR_FLAG) & "BeetlesPresentFirstYear" %in% names(data),
  "BeetlesPresentFirstYear",
  "BeetlesPresent"
)

cat(sprintf("Initial infested trees: %d\n", sum(data$Infested, na.rm = TRUE)))



################################################################################################################
############ Initializing Parallel Sims ####################################################################
################################################################################################################


if (RUN_PARALLEL) {
  
  ABM_simulation <- function(current_loop, current_detection, current_removal) {
    
    
    ################################################################################################################
    ############ Define World Bounds ##############################################################
    ################################################################################################################
    
    min_x <- min(data$x, na.rm = TRUE)
    max_x <- max(data$x, na.rm = TRUE)
    min_y <- min(data$y, na.rm = TRUE)
    max_y <- max(data$y, na.rm = TRUE)
    
    # Step 2: Add a margin around the edges (20% buffer)
    offset_x <- max(abs(min_x), abs(max_x)) * 0.2
    offset_y <- max(abs(min_y), abs(max_y)) * 0.2
    
    world_bounds <- list(
      min_x = min_x - offset_x,
      max_x = max_x + offset_x,
      min_y = min_y - offset_y,
      max_y = max_y + offset_y
    )
    
    
    ################################################################################################################
    ############ Initialize Trees as Data Table   ###############################################
    ################################################################################################################
    
    to_bool <- function(x, na_as = FALSE) {
      if (is.logical(x)) y <- x
      else if (is.numeric(x)) y <- x != 0
      else if (is.character(x)) { ux <- toupper(trimws(x)); y <- ux %in% c("TRUE","T","1","YES","Y") }
      else y <- as.logical(x)
      y[is.na(y)] <- na_as
      y
    }
    
    initialize_trees <- function(data) {
      # Infested is the source of truth; BeetlesPresent is derived for compatibility
      required_columns <- c("x", "y", "DBH", "TreeID", "Infested")
      missing_columns  <- setdiff(required_columns, colnames(data))
      if (length(missing_columns) > 0) {
        stop(sprintf("Error: Missing required column(s): %s", paste(missing_columns, collapse = ", ")))
      }
      
      trees <- as.data.table(data)
      
      # normalize seed column and enforce stable types
      inf_mask <- to_bool(trees$Infested, na_as = FALSE)
      trees[, TreeID := as.character(TreeID)]
      
      trees[, `:=`(
        color    = fifelse(inf_mask, "red", "green"),
        Infested = inf_mask,          # ensure strict logical
        SPScore  = 0L,
        who      = .I
      )]
      
      # keep this only as a *derived* compatibility column — do NOT use to seed
      trees[, BeetlesPresent := ifelse(Infested, "yes", "no")]
      trees[, Infested_Tick := as.integer(NA)]
      
      setnames(trees, old = c("x", "y"), new = c("xcor", "ycor"), skip_absent = TRUE)
      
      return(trees)
    }
    
    trees <- initialize_trees(data)
    # Load GIS imagery prepared by Preprocessing.R.
    gis_rast <- if (!is.null(GIS_BACKGROUND_FILE)) terra::rast(GIS_BACKGROUND_FILE) else NULL
    
    # Guard against seed drift
    expected_inf <- sum(to_bool(data$Infested, na_as = FALSE))
    if (sum(trees$Infested) != expected_inf) {
      stop(sprintf("Seed mismatch after initialize_trees(): expected %d, got %d",
                   expected_inf, sum(trees$Infested)))
    }
    
    trees[, removed := FALSE]
    trees[, Detection_Tick := NA_integer_]
    trees[, Removal_Tick   := NA_integer_]
    
    ################################################################################################################
    ############ Construct Risk List ##############################################################
    ################################################################################################################
    
    risk_list_idx <- function(trees, short_idx, removed_idx,
                              tick, gen_time = CONFIG$GENERATION_TIME,
                              previous_risk_idx = NULL, new_infest_idx = NULL) {
      
      # Eligible sources this tick: red, not removed, and either seeded (NA age) or aged ≥ gen_time
      age_ok_now  <- is.na(trees$Infested_Tick) | ((tick - trees$Infested_Tick) >= gen_time)
      sources_now <- which(trees$color == "red" & !trees$removed & age_ok_now)
      
      if (is.null(previous_risk_idx)) {
        # Tick 1: build from all eligible sources
        neighbor_idx <- unique(unlist(lapply(sources_now, short_idx$getter), use.names = FALSE))
        candidate_idx <- unique(c(sources_now, neighbor_idx))
      } else {
        # Incremental: add only sources that JUST became eligible this tick
        age_ok_prev  <- is.na(trees$Infested_Tick) | ((tick - 1L - trees$Infested_Tick) >= gen_time)
        sources_prev <- which(trees$color == "red" & !trees$removed & age_ok_prev)
        just_matured <- setdiff(sources_now, sources_prev)
        
        neighbor_idx <- unique(unlist(lapply(just_matured, short_idx$getter), use.names = FALSE))
        candidate_idx <- unique(c(previous_risk_idx, just_matured, neighbor_idx))
      }
      
      # Never target removed trees
      final_idx <- setdiff(candidate_idx, removed_idx)
      return(final_idx)
    }
    
    ################################################################################################################
    ############ Infesting Trees ####################################################################################
    ################################################################################################################
    
    infest_trees <- function(trees, risk_idx, tick, proximity_idx, short_idx) {
      
      ### — Early exit if nothing to do —
      if (length(risk_idx) == 0) {
        return(list(
          trees               = trees,
          newly_infested_ids  = character(0),
          newly_infested_rows = data.frame()
        ))
      }
      
      ### — 1) Extract risk-subset attributes (by index) —
      risk_dbh   <- trees[risk_idx, DBH]
      risk_color <- trees[risk_idx, color]
      risk_ids   <- trees[risk_idx, TreeID]
      
      ### — 2) Filter Risk List to green trees —
      green_mask <- risk_color == "green"
      green_mask[is.na(green_mask)] <- FALSE
      
      if (!any(green_mask)) {
        return(list(
          trees               = trees,
          newly_infested_ids  = character(0),
          newly_infested_rows = data.frame()
        ))
      }
      
      risk_idx <- risk_idx[green_mask]
      risk_ids <- risk_ids[green_mask]
      risk_dbh <- risk_dbh[green_mask]
      
      ### — 3) Build global state map —
      infected_flags <- trees$color %in% c("red", "purple")
      coords         <- as.matrix(trees[, .(xcor, ycor)])
      
      ### — 4) Precompute DBH effect for each risk agent —
      dbh_effect_map <- DBH_term(risk_dbh)
      
      ### — 5) Calculate SPscore using long and short proximity matrices —
      n <- length(risk_idx)
      sp_score    <- integer(n)
      count_long  <- integer(n)
      count_short <- integer(n)
      
      for (j in seq_len(n)) {
        i <- risk_idx[j]
        ln <- proximity_idx$getter(i)
        sn <- short_idx$getter(i)
        
        cl <- sum(infected_flags[ln])
        cs <- sum(infected_flags[sn])
        
        sp_score[j]    <- cl + cs
        count_long[j]  <- cl
        count_short[j] <- cs
      }
      
      ### — 6) Filter to trees with infected neighbors —
      neighbor_sum <- count_long + count_short
      valid_mask   <- neighbor_sum > 0
      valid_mask[is.na(valid_mask)] <- FALSE
      
      if (!any(valid_mask)) {
        return(list(
          trees               = trees,
          newly_infested_ids  = character(0),
          newly_infested_rows = data.frame()
        ))
      }
      
      valid_idx     <- risk_idx[valid_mask]
      valid_ids     <- risk_ids[valid_mask]
      valid_sp      <- sp_score[valid_mask]
      valid_dbh_eff <- dbh_effect_map[valid_mask]
      valid_dbh     <- risk_dbh[valid_mask]
      
      ### — 7) Calculate distance to nearest infested tree —
      min_dist_vec <- numeric(length(valid_idx))
      for (j in seq_along(valid_idx)) {
        i <- valid_idx[j]
        neighbors <- proximity_idx$getter(i)
        if (length(neighbors) == 0L) {
          min_dist_vec[j] <- NA_real_
          next
        }
        infected_neighbors <- neighbors[infected_flags[neighbors]]
        if (length(infected_neighbors) == 0L) {
          min_dist_vec[j] <- NA_real_
          next
        }
        dx <- coords[infected_neighbors, 1] - coords[i, 1]
        dy <- coords[infected_neighbors, 2] - coords[i, 2]
        min_dist_vec[j] <- sqrt(min(dx^2 + dy^2, na.rm = TRUE))
      }
      
      ### — 8) Calculate infestation probabilities —
      sp_eff_vec      <- SP_term(valid_sp)
      dist_eff_vec    <- distance_term(min_dist_vec)
      infest_prob_vec <- sp_eff_vec * dist_eff_vec * valid_dbh_eff
      
      ### — 9) Draw infection results —
      rand_vec    <- runif(length(valid_idx))
      infect_mask <- rand_vec < infest_prob_vec
      newly_idx   <- valid_idx[infect_mask]
      newly_ids   <- valid_ids[infect_mask]
      
      ### — 10) Build infection log in bulk (NO SPLIT) —
      df_all <- data.frame(
        TreeID           = valid_ids,
        Infestation_Tick = tick,
        min_dist         = min_dist_vec,
        distance_effect  = dist_eff_vec,
        sp_score         = valid_sp,
        sp_effect        = sp_eff_vec,
        dbh              = valid_dbh,
        dbh_effect       = valid_dbh_eff,
        infest_prob      = infest_prob_vec,
        stringsAsFactors = FALSE
      )
      newly_infested_df <- df_all[infect_mask, , drop = FALSE]
      
      ### — 11) Update tree states in-place —
      if (length(newly_idx) > 0) {
        trees[newly_idx, `:=`(
          color         = "red",
          Infested      = TRUE,
          Infested_Tick = tick
        )]
      }
      
      return(list(
        trees               = trees,
        newly_infested_ids  = newly_ids,
        newly_infested_rows = newly_infested_df
      ))
    }
    
    
    ################################################################################################################
    ############ Supporting Functions ##############################################################################
    ################################################################################################################
    
    ######## Calculate SP Score ########################################################################################################
    
    calculate_sp_score <- function(i, proximity_idx, short_idx, infected_flags) {
      long_neighbors  <- proximity_idx$getter(i)
      short_neighbors <- short_idx$getter(i)
      count_long  <- sum(infected_flags[long_neighbors])
      count_short <- sum(infected_flags[short_neighbors])
      sp_score <- count_long + count_short
      return(list(sp_score = sp_score, count_long = count_long, count_short = count_short))
    }
    
    ######## Calculate SP Term ########################################################################################################
    
    # Call source pressure probability (p_SP) from the lookup table
    
    SP_term <- function(sp_score) {
      idx <- vapply(sp_score, function(s) which.min(abs(sp_lookup$SPScore_center - s)), integer(1))
      sp_lookup$P_Infested_Binned[idx]
    }
    
    ######## Calculate Nearest Infested Neighbor ########################################################################################################
    
    calculate_min_distance <- function(tree_idx, coords, proximity_matrix, infected_flags) {
      neighbors <- proximity_matrix$getter(tree_idx)
      if (is.null(neighbors) || length(neighbors) == 0) return(NA_real_)
      
      # Filter to red or purple neighbors
      infected_ids <- neighbors[infected_flags[neighbors]]
      if (length(infected_ids) == 0) return(NA_real_)
      
      # Compute Euclidean distances
      dx <- coords[infected_ids, 1] - coords[tree_idx, 1]
      dy <- coords[infected_ids, 2] - coords[tree_idx, 2]
      dists <- sqrt(dx^2 + dy^2)
      
      return(min(dists, na.rm = TRUE))
    }
    
    ######## Calculate Distance Term ########################################################################################################
    
    distance_term <- function(r) {
      G_infinf <- G_inf_inf(r)
      G_uninf_inf <- G_cross_uninf_inf(r)
      return(G_infinf / (G_infinf + G_uninf_inf))
    }
    
    ######## Calculate DBH Term ########################################################################################################
    
    # Call DBH infestation probability (p_DBH) from the lookup table
    DBH_term <- function(dbh) {
      idx <- vapply(dbh, function(d) which.min(abs(dbh_lookup$DBH_center - d)), integer(1))
      dbh_lookup$P_Infested_Binned[idx]
    }
    
    
    ################################################################################################################
    ############ Surveying and Detecting Trees ####################################################################################
    ################################################################################################################
    
    detect_trees <- function(trees, detect_idx, tick, detection_count_vector) {
      
      ######## Set Detection Probability ########
      if (is.null(CONFIG$DETECTION_RATE)) {
        stop("CONFIG$DETECTION_RATE must be set to a value between 0 and 1")
      }
      detection_prob <- CONFIG$DETECTION_RATE
      if (length(detection_prob) > 1L) {
        if (tick <= length(detection_prob)) {
          detection_prob <- detection_prob[tick]
        } else {
          detection_prob <- detection_prob[length(detection_prob)]
        }
      }
      if (detection_prob < 0 || detection_prob > 1) {
        stop("DETECTION_RATE must be between 0 and 1")
      }
      
      ######## Number of Detection Events This Tick ########
      n_events <- if (length(detection_count_vector) == 1) {
        detection_count_vector[1]
      } else if (tick <= length(detection_count_vector)) {
        detection_count_vector[tick]
      } else {
        detection_count_vector[length(detection_count_vector)]
      }
      
      if (n_events == 0L) {
        return(list(
          trees                          = trees,
          turned_purple_idx              = integer(0),
          detected_trees_count           = 0L,
          detected_uninfested_tree_count = 0L,
          detection_removal_groups       = list()
        ))
      }
      
      ######## Extract & Pre-alloc ########
      color_vec      <- trees[["color"]]
      removed_vec    <- trees[["removed"]]
      detection_tick <- trees[["Detection_Tick"]]
      
      detection_removal_groups       <- vector("list", n_events)
      drg_ptr                        <- 1L
      turned_purple_idx              <- integer(n_events * 5)
      tp_ptr                         <- 1L
      detected_trees_count           <- 0L
      detected_uninfested_tree_count <- 0L
      
      live_idx <- which(!removed_vec)
      
      ######## Guard: no live trees ########
      if (length(live_idx) == 0L) {
        return(list(
          trees                          = trees,
          turned_purple_idx              = integer(0),
          detected_trees_count           = 0L,
          detected_uninfested_tree_count = 0L,
          detection_removal_groups       = list()
        ))
      }
      
      ######## Main Loop ########
      for (i in seq_len(n_events)) {
        trigger_idx <- sample(live_idx, 1)
        
        # always use detection proximity matrix
        neighbors <- detect_idx$getter(trigger_idx)
        valid_nb  <- neighbors[!removed_vec[neighbors]]
        group_idx <- unique(c(trigger_idx, valid_nb))
        
        # current colors for the surveyed group
        gc <- color_vec[group_idx]
        
        ######## Mark surveyed ########
        newly_surveyed <- is.na(detection_tick[group_idx])
        if (any(newly_surveyed)) {
          newly_idx <- group_idx[newly_surveyed]
          detection_tick[newly_idx] <- tick
          detected_uninfested_tree_count <- detected_uninfested_tree_count +
            sum(gc[newly_surveyed] == "green")
        }
        
        ######## Detection only on red trees ########
        red_i <- group_idx[gc == "red"]
        
        if (length(red_i) > 0) {
          mask  <- runif(length(red_i)) < detection_prob
          det_i <- red_i[mask]
          
          if (length(det_i) > 0) {
            # flip detected red trees to purple
            color_vec[det_i] <- "purple"
            
            # record detected trees
            L <- length(det_i)
            turned_purple_idx[tp_ptr + seq_len(L) - 1] <- det_i
            tp_ptr               <- tp_ptr + L
            detected_trees_count <- detected_trees_count + L
            
            # ONLY groups with an actual detection become removal candidates
            detection_removal_groups[[drg_ptr]] <- group_idx
            drg_ptr <- drg_ptr + 1L
          }
        }
      }
      
      ######## Trim outputs ########
      turned_purple_idx <- unique(turned_purple_idx[seq_len(tp_ptr - 1)])
      
      if (drg_ptr > 1L) {
        detection_removal_groups <- detection_removal_groups[seq_len(drg_ptr - 1L)]
      } else {
        detection_removal_groups <- list()
      }
      
      data.table::set(trees, j = "color",          value = color_vec)
      data.table::set(trees, j = "Detection_Tick", value = detection_tick)
      
      return(list(
        trees                          = trees,
        turned_purple_idx              = turned_purple_idx,
        detected_trees_count           = detected_trees_count,
        detected_uninfested_tree_count = detected_uninfested_tree_count,
        detection_removal_groups       = detection_removal_groups
      ))
    }
    
    
    ################################################################################################################
    ############ Removing Trees ####################################################################################
    ################################################################################################################
    
    remove_trees <- function(trees, proximity_idx, short_idx, tick,
                             removal_count_vector,
                             detection_removal_set,
                             removed_idx) {
      
      removed_red_tree_count    <- 0
      removed_green_tree_count  <- 0
      removed_purple_tree_count <- 0
      removed_trees             <- 0
      
      ######## Determine How Many Groups to Remove This Tick ########
      removals_this_tick <- if (length(removal_count_vector) == 1) {
        removal_count_vector[1]
      } else if (tick <= length(removal_count_vector)) {
        removal_count_vector[tick]
      } else {
        removal_count_vector[length(removal_count_vector)]
      }
      
      ######## No Groups Available for Removal ########
      if (length(detection_removal_set) == 0) {
        return(list(
          trees                     = trees,
          proximity_matrix          = proximity_idx,
          short_proximity_matrix    = short_idx,
          removed_idx               = removed_idx,
          detection_removal_set     = detection_removal_set,
          removed_red_tree_count    = 0,
          removed_green_tree_count  = 0,
          removed_purple_tree_count = 0,
          removed_trees             = 0
        ))
      }
      
      ######## Select Groups Based on REMOVAL_PREFERENCE ########
      available_indices <- seq_along(detection_removal_set)
      
      if (REMOVAL_PREFERENCE == "random") {
        selected_indices <- sample(available_indices, min(removals_this_tick, length(available_indices)))
        
      } else if (REMOVAL_PREFERENCE == "infestation density") {
        group_purple_counts <- sapply(detection_removal_set, function(group) {
          sum(trees[group, color] == "purple", na.rm = TRUE)
        })
        ranked <- order(group_purple_counts, decreasing = TRUE)
        selected_indices <- head(ranked, removals_this_tick)
        
      } else if (REMOVAL_PREFERENCE == "cost") {
        group_dbh_totals <- sapply(detection_removal_set, function(group) {
          sum(trees[group, DBH], na.rm = TRUE)
        })
        ranked <- order(group_dbh_totals, decreasing = FALSE)
        selected_indices <- head(ranked, removals_this_tick)
        
      } else {
        stop("Invalid REMOVAL_PREFERENCE. Use 'random', 'infestation density', or 'cost'.")
      }
      
      ######## Remove Selected Groups ########
      selected_groups       <- detection_removal_set[selected_indices]
      detection_removal_set <- detection_removal_set[-selected_indices]
      idx_to_remove         <- unique(unlist(selected_groups))
      
      ######## Filter to Only Live Indices ########
      live_idx      <- which(!trees$removed)
      idx_to_remove <- intersect(idx_to_remove, live_idx)
      
      if (length(idx_to_remove) == 0) {
        return(list(
          trees                     = trees,
          proximity_matrix          = proximity_idx,
          short_proximity_matrix    = short_idx,
          removed_idx               = removed_idx,
          detection_removal_set     = detection_removal_set,
          removed_red_tree_count    = 0,
          removed_green_tree_count  = 0,
          removed_purple_tree_count = 0,
          removed_trees             = 0
        ))
      }
      
      ######## Update Global Removal Tracker ########
      removed_idx <- union(removed_idx, idx_to_remove)
      
      ######## Count Colors of Trees Being Removed ########
      remove_colors <- trees[idx_to_remove, color]
      removed_red_tree_count    <- sum(remove_colors == "red")
      removed_green_tree_count  <- sum(remove_colors == "green")
      removed_purple_tree_count <- sum(remove_colors == "purple")
      removed_trees             <- length(remove_colors)
      
      
      trees[idx_to_remove, removed := TRUE]
      trees[idx_to_remove, Removal_Tick := tick]
      
      return(list(
        trees                     = trees,
        proximity_matrix          = proximity_idx,
        short_proximity_matrix    = short_idx,
        removed_idx               = removed_idx,
        detection_removal_set     = detection_removal_set,
        removed_red_tree_count    = removed_red_tree_count,
        removed_green_tree_count  = removed_green_tree_count,
        removed_purple_tree_count = removed_purple_tree_count,
        removed_trees             = removed_trees
      ))
    }
    
    ################################################################################################################
    ############ Snapshots ###########################################################################################
    ################################################################################################################
    
    save_frame <- function(world_bounds, trees, tick, output_folder, current_loop) {
      if (!dir.exists(output_folder)) {
        dir.create(output_folder, recursive = TRUE)
      }
      
      file_path <- file.path(
        output_folder,
        add_prefix(paste0(STATECALL, "_TreeSnapshot_Loop", current_loop, "_Tick", tick, ".png"))
      )
      
      # Use projected meters only in GIS plots; simulation coordinates stay in km.
      use_gis <- !is.null(gis_rast)
      scale <- if (use_gis) 1000 else 1
      tree_x <- trees[["xcor"]] * scale
      tree_y <- trees[["ycor"]] * scale
      tree_colors <- trees[["color"]]
      removed_flag <- trees[["removed"]]
      infestation_tick <- trees[["Infested_Tick"]]
      
      # Dynamic: frame all currently displayed tree states, including removed if selected.
      drawable <- (tree_colors %in% DISPLAY_TREE_COLORS & !removed_flag) |
        (removed_flag & "removed" %in% DISPLAY_TREE_COLORS)
      valid_idx <- which(is.finite(tree_x) & is.finite(tree_y))
      # Outliers remain in the simulation but cannot determine snapshot bounds.
      if (!is.null(GIS_FRAME_KEEP_IDX)) {
        valid_idx <- intersect(valid_idx, GIS_FRAME_KEEP_IDX)
      }
      display_idx <- valid_idx[drawable[valid_idx]]
      
      if (ZOOM_MODE == "static" && use_gis && !is.null(GIS_INITIAL_BOUNDS)) {
        # Preprocessing.R computes these bounds from trees retained for framing.
        x_min <- GIS_INITIAL_BOUNDS[["xmin"]]
        x_max <- GIS_INITIAL_BOUNDS[["xmax"]]
        y_min <- GIS_INITIAL_BOUNDS[["ymin"]]
        y_max <- GIS_INITIAL_BOUNDS[["ymax"]]
      } else {
        idx <- if (ZOOM_MODE == "dynamic" && length(display_idx)) display_idx else valid_idx
        if (!length(idx)) {
          warning(sprintf("No valid snapshot coordinates at Tick %d", tick))
          return(invisible(NULL))
        }
        xr <- range(tree_x[idx])
        yr <- range(tree_y[idx])
        x_min <- xr[1] - diff(xr) * 0.05
        x_max <- xr[2] + diff(xr) * 0.05
        y_min <- yr[1] - diff(yr) * 0.05
        y_max <- yr[2] + diff(yr) * 0.05
      }
      
      if (use_gis) {
        # Expand the shorter dimension instead of stretching the geographic image.
        center_x <- (x_min + x_max) / 2
        center_y <- (y_min + y_max) / 2
        half_span <- max(x_max - x_min, y_max - y_min, 1000) * 1.05 / 2
        x_min <- center_x - half_span; x_max <- center_x + half_span
        y_min <- center_y - half_span; y_max <- center_y + half_span
      }
      
      tryCatch({
        png(file_path, width = 1000, height = 1000)
        on.exit(dev.off(), add = TRUE)
        
        if (use_gis) {
          par(mar = c(5, 4, 4, 2), pty = "s")
          plot(NA, xlim = c(x_min, x_max), ylim = c(y_min, y_max),
               asp = 1, xaxs = "i", yaxs = "i",
               main = paste("Tree State at Tick", tick),
               xlab = "EPSG:3857 X (m)", ylab = "EPSG:3857 Y (m)")
        } else {
          plot(NA, xlim = c(x_min, x_max), ylim = c(y_min, y_max),
               main = paste("Tree State at Tick", tick),
               xlab = "X coordinate", ylab = "Y coordinate")
        }
        
        # Gray background is retained if GIS is disabled or the raster crop fails.
        rect(par("usr")[1], par("usr")[3], par("usr")[2], par("usr")[4],
             col = "gray90", border = NA)
        if (use_gis) {
          tryCatch({
            map_view <- terra::crop(
              gis_rast, terra::ext(x_min, x_max, y_min, y_max), snap = "out"
            )
            terra::plotRGB(map_view, add = TRUE, mar = NA, axes = FALSE)
          }, error = function(e) {
            warning(sprintf("GIS background unavailable at Tick %d: %s", tick, conditionMessage(e)))
          })
        }
        
        # Keep the original per-state dot sizes and drawing order.
        for (col in DISPLAY_TREE_COLORS) {
          if (col == "removed") {
            idx <- which(removed_flag)
            draw_col <- "black"
          } else {
            idx <- which(tree_colors == col & !removed_flag)
            draw_col <- switch(col,
                               green = "#228B22",
                               red = "#CD2626",
                               col)
          }
          if (length(idx) > 0L) {
            points(tree_x[idx], tree_y[idx], pch = 16, col = draw_col,
                   cex = CONFIG$SNAPSHOT_BASE_SIZE)
          }
        }
        
        # Enlarge only still-red, nonremoved trees on their infestation tick.
        if ("red" %in% DISPLAY_TREE_COLORS) {
          new_infest_idx <- if (tick == 0L) {
            which(tree_colors == "red" & !removed_flag)
          } else {
            which(tree_colors == "red" & !is.na(infestation_tick) &
                    infestation_tick == tick & !removed_flag)
          }
          if (length(new_infest_idx) > 0L) {
            points(tree_x[new_infest_idx], tree_y[new_infest_idx],
                   pch = 16, col = "#CD2626", cex = CONFIG$SNAPSHOT_NEW_INFEST_SIZE)
          }
        }
        
        if (use_gis && !is.null(GIS_CREDIT)) {
          mtext(GIS_CREDIT, side = 1, line = 3.8, adj = 1, cex = 0.55)
        }
      }, error = function(e) {
        warning(sprintf("Error in save_frame at Tick %d: %s", tick, conditionMessage(e)))
      })
    }
    
    ################################################################################################################
    ############ The Go Function ############################################################################
    ################################################################################################################
    
    
    go <- function(trees, world_bounds, proximity_idx, short_idx, detect_idx, current_loop, current_detection, current_removal) {
      
      ### === Initialize Tracking Structures === ###
      simulation_summary <- data.frame(
        Tick                = 0:MAX_TICKS,
        Red                 = integer(MAX_TICKS + 1),
        Green               = integer(MAX_TICKS + 1),
        Purple              = integer(MAX_TICKS + 1),
        Removed_Red         = integer(MAX_TICKS + 1),
        Removed_Green       = integer(MAX_TICKS + 1),
        Removed_Purple      = integer(MAX_TICKS + 1),
        Removed_Total       = integer(MAX_TICKS + 1),
        Detected_Total      = integer(MAX_TICKS + 1),
        Detected_Uninfested = integer(MAX_TICKS + 1),
        Newly_Infested      = integer(MAX_TICKS + 1),
        stringsAsFactors    = FALSE
      )
      
      ### === Initial Tracking === ###
      infested_tree_df       <- data.frame()
      removed_idx            <- integer(0)
      detection_removal_set  <- list()
      newly_infested_idx     <- integer(0)
      
      n_red    <- trees[color == "red", .N]
      n_green  <- trees[color == "green", .N]
      n_purple <- trees[color == "purple", .N]
      
      simulation_summary[1, ] <- list(
        Tick                = 0,
        Red                 = n_red,
        Green               = n_green,
        Purple              = n_purple,
        Removed_Red         = 0,
        Removed_Green       = 0,
        Removed_Purple      = 0,
        Removed_Total       = 0,
        Detected_Total      = 0,
        Detected_Uninfested = 0,
        Newly_Infested      = 0
      )
      
      if (isTRUE(CONFIG$SNAPSHOT)) {
        save_frame(world_bounds, trees, 0, output_folder, current_loop)
      }
      
      ### === Main Simulation Loop === ###
      for (tick in 1:MAX_TICKS) {
        
        removed_red_tree_count        <- 0
        removed_green_tree_count      <- 0
        removed_purple_tree_count     <- 0
        removed_trees                 <- 0
        detected_trees_count          <- 0
        detected_uninfested_tree_count <- 0
        newly_infested_tree_count     <- 0
        
        ######## STEP 1: Risk List Construction ########
        risk_idx <- if (tick == 1) {
          risk_list_idx(trees, short_idx, removed_idx, tick = tick, gen_time = CONFIG$GENERATION_TIME)
        } else {
          risk_list_idx(trees, short_idx, removed_idx, tick = tick, gen_time = CONFIG$GENERATION_TIME,
                        previous_risk_idx = risk_idx, new_infest_idx = newly_infested_idx)
        }
        
        ######## STEP 2a: Infestation Spread ########
        if (length(risk_idx) > 0) {
          inf_res <- infest_trees(trees, risk_idx, tick, proximity_idx, short_idx)
          trees   <- inf_res$trees
          newly_infested_ids <- inf_res$newly_infested_ids
          newly_infested_tree_count <- length(newly_infested_ids)
          
          newly_infested_idx <- trees[TreeID %in% newly_infested_ids, which = TRUE]
          
          if (newly_infested_tree_count > 0) {
            n_red   <- n_red   + newly_infested_tree_count
            n_green <- n_green - newly_infested_tree_count
            if (isTRUE(CONFIG$LOG_INFESTED_RECORDS) &&
                nrow(inf_res$newly_infested_rows) > 0) {
              infested_tree_df <- rbind(infested_tree_df, inf_res$newly_infested_rows)
            }
          }
        } else {
          newly_infested_ids <- character(0)
          newly_infested_idx <- integer(0)
        }
        
        ######## STEP 2b: Survey Events and Detection ########
        det_res                       <- detect_trees(trees, detect_idx, tick, current_detection)
        trees                         <- det_res$trees
        turned_purple_idx             <- det_res$turned_purple_idx
        detected_trees_count          <- det_res$detected_trees_count
        detected_uninfested_tree_count<- det_res$detected_uninfested_tree_count
        
        purpled <- length(turned_purple_idx)
        if (purpled > 0) {
          n_purple <- n_purple + purpled
          n_red    <- n_red    - purpled
        }
        
        detection_removal_set <- if (tick == 1) {
          det_res$detection_removal_groups
        } else {
          c(detection_removal_set, det_res$detection_removal_groups)
        }
        
        ######## STEP 2c: Tree Removal ########
        rem_res <- remove_trees(trees, proximity_idx, short_idx, tick,
                                current_removal, detection_removal_set, removed_idx)
        trees                 <- rem_res$trees
        removed_idx           <- rem_res$removed_idx
        detection_removal_set <- rem_res$detection_removal_set
        
        removed_red_tree_count    <- rem_res$removed_red_tree_count
        removed_green_tree_count  <- rem_res$removed_green_tree_count
        removed_purple_tree_count <- rem_res$removed_purple_tree_count
        removed_trees             <- rem_res$removed_trees
        
        n_red    <- n_red    - removed_red_tree_count
        n_green  <- n_green  - removed_green_tree_count
        n_purple <- n_purple - removed_purple_tree_count
        
        if (isTRUE(CONFIG$SNAPSHOT)) {
          save_frame(world_bounds, trees, tick, output_folder, current_loop)
        }
        
        ######## STEP 3: Log Tick Summary ########
        simulation_summary[tick + 1, ] <- list(
          Tick = tick,
          Red = n_red,
          Green = n_green,
          Purple = n_purple,
          Removed_Red = removed_red_tree_count,
          Removed_Green = removed_green_tree_count,
          Removed_Purple = removed_purple_tree_count,
          Removed_Total = removed_trees,
          Detected_Total = detected_trees_count,
          Detected_Uninfested = detected_uninfested_tree_count,
          Newly_Infested = newly_infested_tree_count
        )
        
      }
      
      infested_tree_records <- as.data.table(infested_tree_df)
      return(list(
        simulation_summary    = simulation_summary,
        infested_tree_records = infested_tree_records
      ))
    }
    
    ################################################################################################################
    ############ Running the Sim ###########################################################################################
    ################################################################################################################
    
    results <- go(trees, world_bounds, proximity_idx, short_idx, detect_idx, current_loop, current_detection, current_removal)
    
    simulation_summary    <- results$simulation_summary
    infested_tree_records <- results$infested_tree_records
    
    infested_tree_records[, Simulation_ID := current_loop]
    
    # Build per‐tree handling record
    tree_handling_record <- trees[, .(
      TreeID,
      x                = xcor,
      y                = ycor,
      Infested         = Infested,
      Infestation_Tick = Infested_Tick,
      Detected         = !is.na(Detection_Tick),
      Detection_Tick   = Detection_Tick,
      Removed          = removed,
      Removal_Tick     = Removal_Tick
    )]
    
    # Merge in the infestation‐event columns from infested_tree_records
    if (isTRUE(CONFIG$LOG_INFESTED_RECORDS) &&
        nrow(infested_tree_records) > 0 &&
        all(c("TreeID","min_dist","distance_effect","sp_score","sp_effect",
              "dbh","dbh_effect","infest_prob") %in% names(infested_tree_records))) {
      
      infest_metrics <- infested_tree_records[, .(
        TreeID,
        min_dist,
        distance_effect,
        sp_score,
        sp_effect,
        dbh,
        dbh_effect,
        infest_prob
      )]
      
      tree_handling_record <- merge(
        tree_handling_record,
        infest_metrics,
        by    = "TreeID",
        all.x = TRUE     # keep every tree even if it was never infested
      )
    }
    
    ###################################################################################################
    ############ Closing Parallel ##################################################################################
    ################################################################################################################
    
    info = list(
      simulation_summary_loop    = simulation_summary,
      tree_handling_record_loop  = tree_handling_record,
      infested_tree_records_loop = infested_tree_records
    )
    
    return(info)
    
  }
  
  ###################################################################################################
  ############ Running Parallel Simulations ##################################################################################
  ################################################################################################################
  
  if (foreach::getDoParRegistered()) {
    doParallel::stopImplicitCluster()
  }
  
  n.cores <- min(parallel::detectCores() - 1L, 4L)
  my.cluster <- parallel::makeCluster(n.cores, type = "PSOCK")
  doParallel::registerDoParallel(cl = my.cluster)
  
  parallel::clusterEvalQ(my.cluster, {
    `[[.longnb`   <- function(x, i) { out <- x$getter(i); storage.mode(out) <- "integer"; out }
    `[.longnb`    <- function(x, i) lapply(i, x$getter)
    length.longnb <- function(x) x$N
    names.longnb  <- function(x) NULL
    invisible(NULL)
  })
  
  # ---- helpers (pad-to-last + NA-safe scalarizer) ----
  last_val <- function(x) {
    if (length(x) == 0L) stop("Detection/Removal count vectors must have length >= 1")
    x[[length(x)]]
  }
  pad_to <- function(x, n) {
    x <- as.integer(round(x))
    if (any(!is.finite(x))) stop("Detection/Removal counts must be finite numbers")
    if (length(x) == 0L)   stop("Detection/Removal count vectors must have length >= 1")
    if (length(x) >= n) x[seq_len(n)] else c(x, rep.int(last_val(x), n - length(x)))
  }
  scalarize_count <- function(v, tick) {
    if (length(v) == 0L) return(0L)
    v <- as.integer(round(v))
    if (length(v) == 1L) return(max(0L, v[1]))
    if (tick <= length(v) && is.finite(v[tick])) return(max(0L, v[tick]))
    lf <- tail(v[is.finite(v)], 1)
    if (length(lf) == 0L) return(0L)
    max(0L, lf)
  }
  
  safe_choice <- function(x, choices, default) {
    x1 <- tryCatch(as.character(x)[1], error = function(e) NA_character_)
    if (is.null(x1) || is.na(x1) || !nzchar(x1)) return(default)
    m <- match(tolower(x1), tolower(choices))
    if (is.na(m)) default else choices[m]
  }
  sanitize_colors <- function(x) {
    ok <- c("green","red","purple","removed")
    y  <- tryCatch(as.character(x), error = function(e) character())
    y  <- tolower(trimws(y))
    y  <- y[!is.na(y) & nzchar(y)]
    y  <- intersect(ok, y)
    if (!length(y)) ok else unique(y)
  }
  
  # Build per-loop count vectors using pad-to-last
  DETECTION_COUNTS_VECTOR <- pad_to(CONFIG$DETECTION_COUNTS_LIST, LOOP_COUNT)
  REMOVAL_COUNTS_VECTOR   <- pad_to(CONFIG$REMOVAL_COUNTS_LIST,   LOOP_COUNT)
  
  if (LOOP_COUNT > length(CONFIG$DETECTION_COUNTS_LIST) ||
      LOOP_COUNT > length(CONFIG$REMOVAL_COUNTS_LIST)) {
    message("LOOP_COUNT exceeds counts provided; using the last specified value for extra runs.")
  }
  
  parallel::clusterExport(
    my.cluster,
    c(
      # config/state
      "CONFIG","STATECALL","output_folder","DISPLAY_TREE_COLORS","ZOOM_MODE",
      "GIS_BACKGROUND_FILE","GIS_INITIAL_BOUNDS","GIS_FRAME_KEEP_IDX","GIS_CREDIT",
      "REMOVAL_PREFERENCE","MAX_TICKS",
      "USE_FIRST_YEAR_FLAG",
      # data
      "data","proximity_idx","short_idx","detect_idx",
      # helpers + vectors + main
      "scalarize_count","DETECTION_COUNTS_VECTOR","REMOVAL_COUNTS_VECTOR",
      "ABM_simulation","safe_choice","sanitize_colors","add_prefix"
    ),
    envir = .GlobalEnv
  )
  
  
  on.exit({
    parallel::stopCluster(my.cluster)
  }, add = TRUE)
  
  cat("Parallel cluster initialized with", n.cores, "cores.\n")
  
  output <- foreach(
    current_loop = 1:LOOP_COUNT,
    .packages = c("NetLogoR","readr","ggplot2","reshape2","tidyverse","dplyr",
                  "foreach","doParallel","spatstat.geom","data.table"),
    .export   = c("DETECTION_COUNTS_VECTOR","REMOVAL_COUNTS_VECTOR",
                  "scalarize_count","ABM_simulation",
                  "safe_choice","sanitize_colors","add_prefix")
  ) %dopar% {
    # ---- harden all flags on the worker ----
    REMOVAL_PREFERENCE   <- safe_choice(get0("REMOVAL_PREFERENCE", ifnotfound = NA),
                                        c("random","infestation density","cost"), "random")
    ZOOM_MODE            <- safe_choice(get0("ZOOM_MODE", ifnotfound = NA),
                                        c("static","dynamic"), "static")
    
    DISPLAY_TREE_COLORS  <- sanitize_colors(get0("DISPLAY_TREE_COLORS", ifnotfound = character()))
    
    current_detection <- DETECTION_COUNTS_VECTOR[current_loop]
    if (is.na(current_detection)) current_detection <- tail(CONFIG$DETECTION_COUNTS_LIST, 1)
    current_removal   <- REMOVAL_COUNTS_VECTOR[current_loop]
    if (is.na(current_removal))   current_removal   <- tail(CONFIG$REMOVAL_COUNTS_LIST, 1)
    
    current_detection <- max(0L, as.integer(round(current_detection %||% 0L)))
    current_removal   <- max(0L, as.integer(round(current_removal   %||% 0L)))
    
    ABM_simulation(current_loop, current_detection, current_removal)
  }
  
  try(parallel::stopCluster(my.cluster), silent = TRUE)
  cat("Parallel cluster successfully stopped.\n")
  
  all_simulations <- output
  
  simulation_data_list <- lapply(seq_along(all_simulations), function(i) {
    df <- all_simulations[[i]]$simulation_summary_loop
    df$Simulation_ID <- i
    df
  })
  
  infested_records_list <- lapply(seq_along(all_simulations), function(i) {
    dt <- data.table::as.data.table(all_simulations[[i]]$infested_tree_records_loop)
    if (is.null(dt) || nrow(dt) == 0L) return(NULL)
    dt[, Simulation_ID := i]
    dt
  })
  
  if (isTRUE(CONFIG$LOG_INFESTED_RECORDS)) {
    
    infested_records_all <- data.table::rbindlist(
      infested_records_list, use.names = TRUE, fill = TRUE
    )
    
    # Infested Tree Records Output (CSV)
    if (isTRUE(CONFIG$SAVE_INFESTED_CSV)) {
      infested_csv_path <- file.path(
        output_folder,
        add_prefix(paste0(STATECALL, "_infested_tree_records.csv"))
      )
      
      data.table::fwrite(infested_records_all, infested_csv_path)
      cat("Infested-tree records saved to CSV:", infested_csv_path, "\n")
    }
    
  } else {
    infested_records_all <- NULL
    cat("LOG_INFESTED_RECORDS = FALSE; skipping infested-tree record aggregation and save.\n")
    
  }
  
  ################################################################################################################
  ############ Save Infested Tree Locations by Year RDS ##########################################################
  ################################################################################################################
  
  if (isTRUE(CONFIG$LOG_INFESTED_RECORDS) &&
      isTRUE(CONFIG$SAVE_INFESTED_TREE_LOCATIONS_RDS)) {
    
    infested_location_rds_path <- file.path(
      output_folder,
      add_prefix(paste0(STATECALL, "_infested_tree_locations_by_year.rds"))
    )
    
    if (!is.null(infested_records_all) && nrow(infested_records_all) > 0) {
      
      # Pull x/y coordinates from each simulation's tree handling record.
      # Keep Simulation_ID because parallel runs reuse the same TreeID values.
      tree_locations_all <- data.table::rbindlist(
        lapply(seq_along(all_simulations), function(i) {
          dt <- data.table::as.data.table(all_simulations[[i]]$tree_handling_record_loop)
          if (is.null(dt) || nrow(dt) == 0L) return(NULL)
          
          dt[, .(
            Simulation_ID = i,
            TreeID,
            x,
            y
          )]
        }),
        use.names = TRUE,
        fill = TRUE
      )
      
      # Use the infestation records as the source of which trees became infested and when.
      infested_tree_locations_by_year <- merge(
        infested_records_all[, .(
          Simulation_ID,
          TreeID,
          Infestation_Year = Infestation_Tick
        )],
        tree_locations_all,
        by    = c("Simulation_ID", "TreeID"),
        all.x = TRUE
      )
      
      data.table::setcolorder(
        infested_tree_locations_by_year,
        c("Simulation_ID", "TreeID", "x", "y", "Infestation_Year")
      )
      
      data.table::setorder(
        infested_tree_locations_by_year,
        Simulation_ID,
        Infestation_Year,
        TreeID
      )
      
    } else {
      
      infested_tree_locations_by_year <- data.table::data.table(
        Simulation_ID     = integer(),
        TreeID            = integer(),
        x                 = numeric(),
        y                 = numeric(),
        Infestation_Year  = integer()
      )
    }
    
    saveRDS(infested_tree_locations_by_year, infested_location_rds_path)
    cat("Infested tree location/year records saved to RDS:", infested_location_rds_path, "\n")
  }
  
  ################################################################################################################
  ############ Organize Data ##############################################################
  ################################################################################################################
  
  # Combine all summaries into a single data.table
  combined_simulation_data <- rbindlist(simulation_data_list, use.names = TRUE)
  
  # Tag detection/removal counts for each Simulation_ID (use padded vectors)
  sim_settings <- data.table(
    Simulation_ID   = seq_len(LOOP_COUNT),
    Detection_Count = DETECTION_COUNTS_VECTOR,
    Removal_Count   = REMOVAL_COUNTS_VECTOR
  )
  
  combined_simulation_data <- merge(
    combined_simulation_data,
    sim_settings,
    by = "Simulation_ID",
    all.x = TRUE,
    sort = FALSE
  )
  setorder(combined_simulation_data, Simulation_ID, Tick)
  
  # Add cumulative columns (grouped by Simulation_ID)
  combined_simulation_data[, `:=`(
    Cumulative_Removed_Purple = cumsum(Removed_Purple),
    Cumulative_Removed_Red    = cumsum(Removed_Red),
    Cumulative_Removed_Total  = cumsum(Removed_Total),
    Cumulative_Purple         = cumsum(Removed_Purple) + Purple,
    Green_Red_Sum             = Green + Red
  ), by = Simulation_ID]
  
  # Average each output across all simulation runs at each tick.
  average_results <- combined_simulation_data[, .(
    Red                       = mean(Red),
    Green                     = mean(Green),
    Purple                    = mean(Purple),
    Removed_Red               = mean(Removed_Red),
    Removed_Green             = mean(Removed_Green),
    Removed_Purple            = mean(Removed_Purple),
    Removed_Total             = mean(Removed_Total),
    Detected_Total            = mean(Detected_Total),
    Detected_Uninfested       = mean(Detected_Uninfested),
    Cumulative_Removed_Purple = mean(Cumulative_Removed_Purple),
    Cumulative_Removed_Red    = mean(Cumulative_Removed_Red),
    Cumulative_Removed_Total  = mean(Cumulative_Removed_Total),
    Cumulative_Purple         = mean(Cumulative_Purple),
    Green_Red_Sum             = mean(Green_Red_Sum)
  ), by = Tick]
  
  ################################################################################################################
  ############ Save Results #######################################################################################
  ################################################################################################################
  
  if (isTRUE(CONFIG$SAVE_SUMMARY_CSV)) {
    
    out_csv <- file.path(
      output_folder,
      add_prefix(paste0(STATECALL, "_combined_simulation_results.csv"))
    )
    
    data.table::fwrite(combined_simulation_data, out_csv)
    cat("Combined simulation saved to CSV:", out_csv, "\n")
    
  }
  
  ################################################################################################################
  ############ Save Configuration and Sheets #################################################################################
  ################################################################################################################
  
  flatten_config <- function(cfg, parent = NULL) {
    res <- data.frame(Setting = character(), Value = character(), stringsAsFactors = FALSE)
    
    for (nm in names(cfg)) {
      full_nm <- if (is.null(parent)) nm else paste(parent, nm, sep = ".")
      val     <- cfg[[nm]]
      
      if (is.list(val) && !is.atomic(val)) {
        res <- rbind(res, flatten_config(val, full_nm))
      } else {
        val_str <- if (length(val) > 1) paste(val, collapse = ", ") else as.character(val)
        res <- rbind(
          res,
          data.frame(Setting = full_nm, Value = val_str, stringsAsFactors = FALSE)
        )
      }
    }
    
    return(res)
  }
  
  config_df       <- flatten_config(CONFIG)
  config_csv_path <- file.path(
    output_folder,
    add_prefix(paste0(STATECALL, "_simulation_config_log.csv"))
  )
  
  fwrite(config_df, config_csv_path)
  cat("Configuration log saved to:", config_csv_path, "\n")
  
  # ——— Write All Outputs to a Single Excel Workbook ———
  if (isTRUE(CONFIG$SAVE_EXCEL_WORKBOOK)) {
    
    if (!requireNamespace("openxlsx", quietly = TRUE)) {
      install.packages("openxlsx", repos = "https://cran.r-project.org")
    }
    
    wb <- createWorkbook()
    
    # Rename column for consistency with instructions
    combined_simulation_data[, Run := Simulation_ID]
    
    # Add all simulation summaries (with per-run tag)
    addWorksheet(wb, "SimulationSummary")
    writeData(wb, "SimulationSummary", combined_simulation_data)
    
    if (isTRUE(CONFIG$LOG_INFESTED_RECORDS) &&
        !is.null(infested_records_all) &&
        nrow(infested_records_all) > 0) {
      addWorksheet(wb, "InfestedRecords")
      writeData(wb, "InfestedRecords", infested_records_all)
    }
    
    # Add average across all simulations
    addWorksheet(wb, "AverageSummary")
    writeData(wb, "AverageSummary", average_results)
    
    addWorksheet(wb, "Config")
    writeData(wb, "Config", config_df)
    
    
    excel_path <- file.path(
      output_folder,
      add_prefix(paste0(STATECALL, "_simulation_results.xlsx"))
    )
    
    saveWorkbook(wb, excel_path, overwrite = TRUE)
    cat("Excel workbook saved to:", excel_path, "\n")
  }
  
  if (isTRUE(CONFIG$SAVE_TREE_HANDLING_RDS)) {
    # Aggregate all tree handling records into a list
    tree_handling_records_list <- lapply(seq_along(all_simulations), function(i) {
      all_simulations[[i]]$tree_handling_record_loop
    })
    names(tree_handling_records_list) <- paste0("Simulation_", seq_along(all_simulations))
    
    tree_handling_rds_path <- file.path(
      output_folder,
      add_prefix(paste0(STATECALL, "_tree_handling_records_list.rds"))
    )
    saveRDS(tree_handling_records_list, tree_handling_rds_path)
    cat("All per-simulation tree handling records saved to:", tree_handling_rds_path, "\n")
  }
  
  ################################################################################################################
  ############ Generate and Save Plots ##########################################################################
  ################################################################################################################
  
  state_colors <- list(
    Red                = "red",
    Green              = "forestgreen",
    Purple             = "purple",
    Removed_Red        = "red",
    Removed_Green      = "forestgreen",
    Removed_Purple     = "purple",
    Removed_Total      = "black",
    Cumulative_Purple  = "purple",
    Cumulative_Removed_Total = "black",
    Green_Red_Sum      = "forestgreen"
  )
  
  plot_simulation_results <- function(
    combined_data, average_data, state, label
  ) {
    base <- ggplot()
    
    # Plot all individual simulation runs in grey
    base <- base +
      geom_line(
        data = combined_data,
        aes(x = Tick, y = .data[[state]], group = Simulation_ID),
        color = "grey80", size = 0.5, alpha = 0.7
      )
    
    # Color for average line (use canonical color for state)
    main_color <- state_colors[[state]]
    if (is.null(main_color)) main_color <- "blue" # fallback
    
    # Draw the average across all simulation runs.
    base <- base +
      geom_line(
        data = average_data,
        aes(x = Tick, y = .data[[state]]),
        color = main_color, size = 1.6
      )
    
    base +
      labs(
        title = label,
        x = "Simulation Time (Ticks)",
        y = "Tree Count"
      ) +
      theme_minimal(base_size = 14) +
      theme(
        plot.title = element_text(face = "bold", size = 16),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(color = "black"),
        legend.position = "none"
      )
  }
  
  if (isTRUE(CONFIG$SAVE_PLOTS_PDF)) {
    pdf_output_path <- file.path(
      output_folder,
      add_prefix(paste0(STATECALL, "_simulation_plots.pdf"))
    )
    pdf(file = pdf_output_path, width = 8, height = 6)
    
    
    
    # === Generate All Standard Plots (must use print()) ===
    print(plot_simulation_results(combined_simulation_data, average_results,
                                  "Red", "Undetected Infested Trees"))
    print(plot_simulation_results(combined_simulation_data, average_results,
                                  "Green", "Uninfested Trees"))
    print(plot_simulation_results(combined_simulation_data, average_results,
                                  "Purple", "Detected Infested Trees"))
    print(plot_simulation_results(combined_simulation_data, average_results,
                                  "Removed_Red", "Removed Undetected Infested Trees"))
    print(plot_simulation_results(combined_simulation_data, average_results,
                                  "Removed_Green", "Removed Uninfested Trees"))
    print(plot_simulation_results(combined_simulation_data, average_results,
                                  "Removed_Purple", "Removed Detected Infested Trees"))
    print(plot_simulation_results(combined_simulation_data, average_results,
                                  "Removed_Total", "Total Removed Trees"))
    print(plot_simulation_results(combined_simulation_data, average_results,
                                  "Cumulative_Purple", "Cumulative Detected Infested Trees"))
    print(plot_simulation_results(combined_simulation_data, average_results,
                                  "Cumulative_Removed_Total", "Cumulative Removed Trees"))
    print(plot_simulation_results(combined_simulation_data, average_results,
                                  "Green_Red_Sum", "Uninfested and Undetected Infested Trees"))
    
    dev.off()
    cat("All plots saved to:", pdf_output_path, "\n")
  }
  
  ################################################################################################################
  ############ Measure Runtime ###################################################################################
  ################################################################################################################
  
  if (exists("start_time")) {
    end_time <- Sys.time()
    cat(sprintf("Total runtime: %.2f seconds\n", as.numeric(end_time - start_time, units = "secs")))
  } else {
    cat("Start time not set. Skipping runtime measurement.\n")
  }
  
  ################################################################################################################
  ############ Initializing Single Sim ####################################################################
  ################################################################################################################
  
} else {
  
  
  ################################################################################################################
  ############ longnb helpers (match parallel behavior) #########################################################
  ################################################################################################################
  
  `[[.longnb`   <- function(x, i) {
    out <- x$getter(i)
    storage.mode(out) <- "integer"
    out
  }
  `[.longnb`    <- function(x, i) lapply(i, x$getter)
  length.longnb <- function(x) x$N
  names.longnb  <- function(x) NULL
  
  ################################################################################################################
  ############ Define World Bounds ##############################################################
  ################################################################################################################
  
  min_x <- min(data$x, na.rm = TRUE)
  max_x <- max(data$x, na.rm = TRUE)
  min_y <- min(data$y, na.rm = TRUE)
  max_y <- max(data$y, na.rm = TRUE)
  
  # Step 2: Add a margin around the edges (20% buffer)
  offset_x <- max(abs(min_x), abs(max_x)) * 0.2
  offset_y <- max(abs(min_y), abs(max_y)) * 0.2
  
  world_bounds <- list(
    min_x = min_x - offset_x,
    max_x = max_x + offset_x,
    min_y = min_y - offset_y,
    max_y = max_y + offset_y
  )
  
  
  ################################################################################################################
  ############ Initialize Trees as Data Table ####################################################################
  ################################################################################################################
  
  to_bool <- function(x, na_as = FALSE) {
    if (is.logical(x)) y <- x
    else if (is.numeric(x)) y <- x != 0
    else if (is.character(x)) { ux <- toupper(trimws(x)); y <- ux %in% c("TRUE","T","1","YES","Y") }
    else y <- as.logical(x)
    y[is.na(y)] <- na_as
    y
  }
  
  initialize_trees <- function(data) {
    # Infested is the source of truth; BeetlesPresent is derived for compatibility
    required_columns <- c("x", "y", "DBH", "TreeID", "Infested")
    missing_columns  <- setdiff(required_columns, colnames(data))
    if (length(missing_columns) > 0) {
      stop(sprintf("Error: Missing required column(s): %s", paste(missing_columns, collapse = ", ")))
    }
    
    trees <- as.data.table(data)
    
    # normalize seed column and enforce stable types
    inf_mask <- to_bool(trees$Infested, na_as = FALSE)
    trees[, TreeID := as.character(TreeID)]
    
    trees[, `:=`(
      color    = fifelse(inf_mask, "red", "green"),
      Infested = inf_mask,          # ensure strict logical
      SPScore  = 0L,
      who      = .I
    )]
    
    # keep this only as a *derived* compatibility column — do NOT use to seed
    trees[, BeetlesPresent := ifelse(Infested, "yes", "no")]
    trees[, Infested_Tick := as.integer(NA)]
    
    setnames(trees, old = c("x","y"), new = c("xcor","ycor"))
    
    return(trees)
  }
  
  trees <- initialize_trees(data)
  # Load GIS imagery prepared by Preprocessing.R.
  gis_rast <- if (!is.null(GIS_BACKGROUND_FILE)) terra::rast(GIS_BACKGROUND_FILE) else NULL
  
  # Guard against seed drift
  expected_inf <- sum(to_bool(data$Infested, na_as = FALSE))
  if (sum(trees$Infested) != expected_inf) {
    stop(sprintf("Seed mismatch after initialize_trees(): expected %d, got %d",
                 expected_inf, sum(trees$Infested)))
  }
  
  trees[, removed := FALSE]
  trees[, Detection_Tick := NA_integer_]
  trees[, Removal_Tick   := NA_integer_]
  
  ################################################################################################################
  ############ Construct Risk List ##############################################################
  ################################################################################################################
  
  risk_list_idx <- function(trees, short_idx, removed_idx,
                            tick, gen_time = CONFIG$GENERATION_TIME,
                            previous_risk_idx = NULL, new_infest_idx = NULL) {
    
    # Eligible sources this tick: red, not removed, and either seeded (NA age) or aged ≥ gen_time
    age_ok_now  <- is.na(trees$Infested_Tick) | ((tick - trees$Infested_Tick) >= gen_time)
    sources_now <- which(trees$color == "red" & !trees$removed & age_ok_now)
    
    if (is.null(previous_risk_idx)) {
      # Tick 1: build from all eligible sources
      neighbor_idx <- unique(unlist(short_idx[sources_now], use.names = FALSE))
      candidate_idx <- unique(c(sources_now, neighbor_idx))
    } else {
      # Incremental: add only sources that JUST became eligible this tick
      age_ok_prev  <- is.na(trees$Infested_Tick) | ((tick - 1L - trees$Infested_Tick) >= gen_time)
      sources_prev <- which(trees$color == "red" & !trees$removed & age_ok_prev)
      just_matured <- setdiff(sources_now, sources_prev)
      
      neighbor_idx <- unique(unlist(short_idx[just_matured], use.names = FALSE))
      candidate_idx <- unique(c(previous_risk_idx, just_matured, neighbor_idx))
    }
    
    # Never target removed trees
    final_idx <- setdiff(candidate_idx, removed_idx)
    return(final_idx)
  }
  
  ################################################################################################################
  ############ Infesting Trees ####################################################################################
  ################################################################################################################
  
  infest_trees <- function(trees, risk_idx, tick, proximity_idx, short_idx) {
    
    ### — Early exit if nothing to do —
    if (length(risk_idx) == 0) {
      return(list(
        trees               = trees,
        newly_infested_ids  = character(0),
        newly_infested_rows = data.frame()
      ))
    }
    
    ### — 1) Extract risk-subset attributes (by index) —
    risk_dbh   <- trees[risk_idx, DBH]
    risk_color <- trees[risk_idx, color]
    risk_ids   <- trees[risk_idx, TreeID]
    
    ### — 2) Filter Risk List to green trees —
    green_mask <- risk_color == "green"
    green_mask[is.na(green_mask)] <- FALSE
    
    if (!any(green_mask)) {
      return(list(
        trees               = trees,
        newly_infested_ids  = character(0),
        newly_infested_rows = data.frame()
      ))
    }
    
    risk_idx <- risk_idx[green_mask]
    risk_ids <- risk_ids[green_mask]
    risk_dbh <- risk_dbh[green_mask]
    
    ### — 3) Build global state map —
    infected_flags <- trees$color %in% c("red", "purple")
    coords         <- as.matrix(trees[, .(xcor, ycor)])
    
    ### — 4) Precompute DBH effect for each risk agent —
    dbh_effect_map <- DBH_term(risk_dbh)
    
    ### — 5) Calculate SPscore using large and small proximity matrices —
    n <- length(risk_idx)
    sp_score    <- integer(n)
    count_long  <- integer(n)
    count_short <- integer(n)
    
    for (j in seq_len(n)) {
      i <- risk_idx[j]
      ln <- proximity_idx$getter(i)
      sn <- short_idx$getter(i)
      
      cl <- sum(infected_flags[ln])
      cs <- sum(infected_flags[sn])
      
      sp_score[j]    <- cl + cs
      count_long[j]  <- cl
      count_short[j] <- cs
    }
    
    ### — 6) Filter to trees with infected neighbors —
    neighbor_sum <- count_long + count_short
    valid_mask   <- neighbor_sum > 0
    valid_mask[is.na(valid_mask)] <- FALSE
    
    if (!any(valid_mask)) {
      return(list(
        trees               = trees,
        newly_infested_ids  = character(0),
        newly_infested_rows = data.frame()
      ))
    }
    
    valid_idx     <- risk_idx[valid_mask]
    valid_ids     <- risk_ids[valid_mask]
    valid_sp      <- sp_score[valid_mask]
    valid_dbh_eff <- dbh_effect_map[valid_mask]
    valid_dbh     <- risk_dbh[valid_mask]
    
    ### — 7) Calculate distance to nearest infested tree —
    min_dist_vec <- numeric(length(valid_idx))
    for (j in seq_along(valid_idx)) {
      i <- valid_idx[j]
      neighbors <- proximity_idx$getter(i)
      if (length(neighbors) == 0L) {
        min_dist_vec[j] <- NA_real_
        next
      }
      infected_neighbors <- neighbors[infected_flags[neighbors]]
      if (length(infected_neighbors) == 0L) {
        min_dist_vec[j] <- NA_real_
        next
      }
      dx <- coords[infected_neighbors, 1] - coords[i, 1]
      dy <- coords[infected_neighbors, 2] - coords[i, 2]
      min_dist_vec[j] <- sqrt(min(dx^2 + dy^2, na.rm = TRUE))
    }
    
    ### — 8) Calculate infestation probabilities —
    sp_eff_vec      <- SP_term(valid_sp)
    dist_eff_vec    <- distance_term(min_dist_vec)
    infest_prob_vec <- sp_eff_vec * dist_eff_vec * valid_dbh_eff
    
    ### — 9) Draw infection results —
    rand_vec    <- runif(length(valid_idx))
    infect_mask <- rand_vec < infest_prob_vec
    newly_idx   <- valid_idx[infect_mask]
    newly_ids   <- valid_ids[infect_mask]
    
    ### — 10) Build infection log in bulk (NO SPLIT) —
    df_all <- data.frame(
      TreeID           = valid_ids,
      Infestation_Tick = tick,
      min_dist         = min_dist_vec,
      distance_effect  = dist_eff_vec,
      sp_score         = valid_sp,
      sp_effect        = sp_eff_vec,
      dbh              = valid_dbh,
      dbh_effect       = valid_dbh_eff,
      infest_prob      = infest_prob_vec,
      stringsAsFactors = FALSE
    )
    newly_infested_df <- df_all[infect_mask, , drop = FALSE]
    
    ### — 11) Update tree states in-place —
    if (length(newly_idx) > 0) {
      trees[newly_idx, `:=`(
        color         = "red",
        Infested      = TRUE,
        Infested_Tick = tick
      )]
    }
    
    return(list(
      trees               = trees,
      newly_infested_ids  = newly_ids,
      newly_infested_rows = newly_infested_df
    ))
  }
  
  ################################################################################################################
  ############ Supporting Functions ##############################################################################
  ################################################################################################################
  
  ######## Calculate SP Score ########################################################################################################
  
  calculate_sp_score <- function(i, proximity_idx, short_idx, infected_flags) {
    long_neighbors  <- proximity_idx[[i]]
    short_neighbors <- short_idx[[i]]
    count_long  <- sum(infected_flags[long_neighbors])
    count_short <- sum(infected_flags[short_neighbors])
    sp_score <- count_long + count_short
    return(list(sp_score = sp_score, count_long = count_long, count_short = count_short))
  }
  
  ######## Calculate SP Term ########################################################################################################
  
  # Call source pressure probability (p_SP) from the lookup table
  SP_term <- function(sp_score) {
    idx <- vapply(sp_score, function(s) which.min(abs(sp_lookup$SPScore_center - s)), integer(1))
    sp_lookup$P_Infested_Binned[idx]
  }
  
  ######## Calculate Nearest Infested Neighbor ########################################################################################################
  
  calculate_min_distance <- function(tree_idx, coords, proximity_matrix, infected_flags) {
    neighbors <- proximity_matrix[[tree_idx]]
    if (is.null(neighbors) || length(neighbors) == 0) return(NA_real_)
    
    # Filter to red or purple neighbors
    infected_ids <- neighbors[infected_flags[neighbors]]
    if (length(infected_ids) == 0) return(NA_real_)
    
    # Compute Euclidean distances
    dx <- coords[infected_ids, 1] - coords[tree_idx, 1]
    dy <- coords[infected_ids, 2] - coords[tree_idx, 2]
    dists <- sqrt(dx^2 + dy^2)
    
    return(min(dists, na.rm = TRUE))
  }
  
  ######## Calculate Distance Term ########################################################################################################
  
  distance_term <- function(r) {
    G_infinf <- G_inf_inf(r)
    G_uninf_inf <- G_cross_uninf_inf(r)
    return(G_infinf / (G_infinf + G_uninf_inf))
  }
  
  ######## Calculate DBH Term ########################################################################################################
  
  # Call DBH infestation probability (p_DBH) from the lookup table
  DBH_term <- function(dbh) {
    idx <- vapply(dbh, function(d) which.min(abs(dbh_lookup$DBH_center - d)), integer(1))
    dbh_lookup$P_Infested_Binned[idx]
  }
  
  ################################################################################################################
  ############ Surveying and Detecting Trees ####################################################################################
  ################################################################################################################
  
  detect_trees <- function(trees, detect_idx, tick, detection_count_vector) {
    
    ######## Set Detection Probability ########
    if (is.null(CONFIG$DETECTION_RATE)) {
      stop("CONFIG$DETECTION_RATE must be set to a value between 0 and 1")
    }
    
    detection_prob <- CONFIG$DETECTION_RATE
    
    if (length(detection_prob) > 1L) {
      if (tick <= length(detection_prob)) {
        detection_prob <- detection_prob[tick]
      } else {
        detection_prob <- detection_prob[length(detection_prob)]
      }
    }
    
    if (detection_prob < 0 || detection_prob > 1) {
      stop("DETECTION_RATE must be between 0 and 1")
    }
    
    ######## Number of Detection Events This Tick ########
    n_events <- if (length(detection_count_vector) == 1) {
      detection_count_vector[1]
    } else if (tick <= length(detection_count_vector)) {
      detection_count_vector[tick]
    } else {
      detection_count_vector[length(detection_count_vector)]
    }
    
    if (n_events == 0L) {
      return(list(
        trees                          = trees,
        turned_purple_idx              = integer(0),
        detected_trees_count           = 0L,
        detected_uninfested_tree_count = 0L,
        detection_removal_groups       = list()
      ))
    }
    
    ######## Extract & Pre-alloc ########
    color_vec      <- trees[["color"]]
    removed_vec    <- trees[["removed"]]
    detection_tick <- trees[["Detection_Tick"]]
    
    detection_removal_groups       <- vector("list", n_events)
    drg_ptr                        <- 1L
    turned_purple_idx              <- integer(n_events * 5L)
    tp_ptr                         <- 1L
    detected_trees_count           <- 0L
    detected_uninfested_tree_count <- 0L
    
    live_idx <- which(!removed_vec)
    
    ######## Guard: no live trees ########
    if (length(live_idx) == 0L) {
      return(list(
        trees                          = trees,
        turned_purple_idx              = integer(0),
        detected_trees_count           = 0L,
        detected_uninfested_tree_count = 0L,
        detection_removal_groups       = list()
      ))
    }
    
    ######## Main Loop ########
    for (i in seq_len(n_events)) {
      
      trigger_idx <- sample(live_idx, 1L)
      
      # always use detection proximity matrix
      neighbors <- detect_idx[[trigger_idx]]
      valid_nb  <- neighbors[!removed_vec[neighbors]]
      group_idx <- unique(c(trigger_idx, valid_nb))
      
      # current colors for the surveyed group
      gc <- color_vec[group_idx]
      
      ######## Mark surveyed ########
      newly_surveyed <- is.na(detection_tick[group_idx])
      
      if (any(newly_surveyed)) {
        newly_idx <- group_idx[newly_surveyed]
        detection_tick[newly_idx] <- tick
        
        detected_uninfested_tree_count <- detected_uninfested_tree_count +
          sum(gc[newly_surveyed] == "green")
      }
      
      ######## Detection only on red trees ########
      red_i <- group_idx[gc == "red"]
      
      if (length(red_i) > 0L) {
        
        mask  <- runif(length(red_i)) < detection_prob
        det_i <- red_i[mask]
        
        if (length(det_i) > 0L) {
          
          # flip detected red trees to purple
          color_vec[det_i] <- "purple"
          
          # record detected trees
          L <- length(det_i)
          turned_purple_idx[tp_ptr + seq_len(L) - 1L] <- det_i
          tp_ptr               <- tp_ptr + L
          detected_trees_count <- detected_trees_count + L
          
          # ONLY groups with an actual detection become removal candidates
          detection_removal_groups[[drg_ptr]] <- group_idx
          drg_ptr <- drg_ptr + 1L
        }
      }
    }
    
    ######## Trim outputs ########
    if (tp_ptr > 1L) {
      turned_purple_idx <- unique(
        turned_purple_idx[seq_len(tp_ptr - 1L)]
      )
    } else {
      turned_purple_idx <- integer(0)
    }
    
    if (drg_ptr > 1L) {
      detection_removal_groups <-
        detection_removal_groups[seq_len(drg_ptr - 1L)]
    } else {
      detection_removal_groups <- list()
    }
    
    data.table::set(trees, j = "color",          value = color_vec)
    data.table::set(trees, j = "Detection_Tick", value = detection_tick)
    
    return(list(
      trees                          = trees,
      turned_purple_idx              = turned_purple_idx,
      detected_trees_count           = detected_trees_count,
      detected_uninfested_tree_count = detected_uninfested_tree_count,
      detection_removal_groups       = detection_removal_groups
    ))
  }
  
  ################################################################################################################
  ############ Removing Trees ####################################################################################
  ################################################################################################################
  
  remove_trees <- function(trees, proximity_idx, short_idx, tick,
                           removal_count_vector,
                           detection_removal_set,
                           removed_idx) {
    
    removed_red_tree_count    <- 0
    removed_green_tree_count  <- 0
    removed_purple_tree_count <- 0
    removed_trees             <- 0
    
    ######## Determine How Many Groups to Remove This Tick ########
    removals_this_tick <- if (length(removal_count_vector) == 1) {
      removal_count_vector[1]
    } else if (tick <= length(removal_count_vector)) {
      removal_count_vector[tick]
    } else {
      removal_count_vector[length(removal_count_vector)]
    }
    
    ######## No Groups Available for Removal ########
    if (length(detection_removal_set) == 0) {
      return(list(
        trees                     = trees,
        proximity_matrix          = proximity_idx,
        short_proximity_matrix    = short_idx,
        removed_idx               = removed_idx,
        detection_removal_set     = detection_removal_set,
        removed_red_tree_count    = 0,
        removed_green_tree_count  = 0,
        removed_purple_tree_count = 0,
        removed_trees             = 0
      ))
    }
    
    ######## Select Groups Based on REMOVAL_PREFERENCE ########
    available_indices <- seq_along(detection_removal_set)
    
    if (REMOVAL_PREFERENCE == "random") {
      selected_indices <- sample(available_indices, min(removals_this_tick, length(available_indices)))
      
    } else if (REMOVAL_PREFERENCE == "infestation density") {
      group_purple_counts <- sapply(detection_removal_set, function(group) {
        sum(trees[group, color] == "purple", na.rm = TRUE)
      })
      ranked <- order(group_purple_counts, decreasing = TRUE)
      selected_indices <- head(ranked, removals_this_tick)
      
    } else if (REMOVAL_PREFERENCE == "cost") {
      group_dbh_totals <- sapply(detection_removal_set, function(group) {
        sum(trees[group, DBH], na.rm = TRUE)
      })
      ranked <- order(group_dbh_totals, decreasing = FALSE)
      selected_indices <- head(ranked, removals_this_tick)
      
    } else {
      stop("Invalid REMOVAL_PREFERENCE. Use 'random', 'infestation density', or 'cost'.")
    }
    
    ######## Remove Selected Groups ########
    selected_groups       <- detection_removal_set[selected_indices]
    detection_removal_set <- detection_removal_set[-selected_indices]
    idx_to_remove         <- unique(unlist(selected_groups))
    
    ######## Filter to Only Live Indices ########
    live_idx      <- which(!trees$removed)
    idx_to_remove <- intersect(idx_to_remove, live_idx)
    
    if (length(idx_to_remove) == 0) {
      return(list(
        trees                     = trees,
        proximity_matrix          = proximity_idx,
        short_proximity_matrix    = short_idx,
        removed_idx               = removed_idx,
        detection_removal_set     = detection_removal_set,
        removed_red_tree_count    = 0,
        removed_green_tree_count  = 0,
        removed_purple_tree_count = 0,
        removed_trees             = 0
      ))
    }
    
    ######## Update Global Removal Tracker ########
    removed_idx <- union(removed_idx, idx_to_remove)
    
    ######## Count Colors of Trees Being Removed ########
    remove_colors <- trees[idx_to_remove, color]
    removed_red_tree_count    <- sum(remove_colors == "red")
    removed_green_tree_count  <- sum(remove_colors == "green")
    removed_purple_tree_count <- sum(remove_colors == "purple")
    removed_trees             <- length(remove_colors)
    
    
    trees[idx_to_remove, removed := TRUE]
    trees[idx_to_remove, Removal_Tick := tick]
    
    return(list(
      trees                     = trees,
      proximity_matrix          = proximity_idx,
      short_proximity_matrix    = short_idx,
      removed_idx               = removed_idx,
      detection_removal_set     = detection_removal_set,
      removed_red_tree_count    = removed_red_tree_count,
      removed_green_tree_count  = removed_green_tree_count,
      removed_purple_tree_count = removed_purple_tree_count,
      removed_trees             = removed_trees
    ))
  }
  
  ################################################################################################################
  ############ Snapshots ###########################################################################################
  ################################################################################################################
  
  save_frame <- function(world_bounds, trees, tick, output_folder) {
    if (!dir.exists(output_folder)) {
      dir.create(output_folder, recursive = TRUE)
    }
    
    file_path <- file.path(
      output_folder,
      add_prefix(paste0(STATECALL, "_TreeSnapshot_Tick", tick, ".png"))
    )
    
    # Use projected meters only in GIS plots; simulation coordinates stay in km.
    use_gis <- !is.null(gis_rast)
    scale <- if (use_gis) 1000 else 1
    tree_x <- trees[["xcor"]] * scale
    tree_y <- trees[["ycor"]] * scale
    tree_colors <- trees[["color"]]
    removed_flag <- trees[["removed"]]
    infestation_tick <- trees[["Infested_Tick"]]
    
    # Dynamic: frame all currently displayed tree states, including removed if selected.
    drawable <- (tree_colors %in% DISPLAY_TREE_COLORS & !removed_flag) |
      (removed_flag & "removed" %in% DISPLAY_TREE_COLORS)
    valid_idx <- which(is.finite(tree_x) & is.finite(tree_y))
    # Outliers remain in the simulation but cannot determine snapshot bounds.
    if (!is.null(GIS_FRAME_KEEP_IDX)) {
      valid_idx <- intersect(valid_idx, GIS_FRAME_KEEP_IDX)
    }
    display_idx <- valid_idx[drawable[valid_idx]]
    
    if (ZOOM_MODE == "static" && use_gis && !is.null(GIS_INITIAL_BOUNDS)) {
      # Preprocessing.R computes these bounds from trees retained for framing.
      x_min <- GIS_INITIAL_BOUNDS[["xmin"]]
      x_max <- GIS_INITIAL_BOUNDS[["xmax"]]
      y_min <- GIS_INITIAL_BOUNDS[["ymin"]]
      y_max <- GIS_INITIAL_BOUNDS[["ymax"]]
    } else {
      idx <- if (ZOOM_MODE == "dynamic" && length(display_idx)) display_idx else valid_idx
      if (!length(idx)) {
        warning(sprintf("No valid snapshot coordinates at Tick %d", tick))
        return(invisible(NULL))
      }
      xr <- range(tree_x[idx])
      yr <- range(tree_y[idx])
      x_min <- xr[1] - diff(xr) * 0.05
      x_max <- xr[2] + diff(xr) * 0.05
      y_min <- yr[1] - diff(yr) * 0.05
      y_max <- yr[2] + diff(yr) * 0.05
    }
    
    if (use_gis) {
      # Expand the shorter dimension instead of stretching the geographic image.
      center_x <- (x_min + x_max) / 2
      center_y <- (y_min + y_max) / 2
      half_span <- max(x_max - x_min, y_max - y_min, 1000) * 1.05 / 2
      x_min <- center_x - half_span; x_max <- center_x + half_span
      y_min <- center_y - half_span; y_max <- center_y + half_span
    }
    
    tryCatch({
      png(file_path, width = 1000, height = 1000)
      on.exit(dev.off(), add = TRUE)
      
      if (use_gis) {
        par(mar = c(5, 4, 4, 2), pty = "s")
        plot(NA, xlim = c(x_min, x_max), ylim = c(y_min, y_max),
             asp = 1, xaxs = "i", yaxs = "i",
             main = paste("Tree State at Tick", tick),
             xlab = "EPSG:3857 X (m)", ylab = "EPSG:3857 Y (m)")
      } else {
        plot(NA, xlim = c(x_min, x_max), ylim = c(y_min, y_max),
             main = paste("Tree State at Tick", tick),
             xlab = "X coordinate", ylab = "Y coordinate")
      }
      
      # Gray background is retained if GIS is disabled or the raster crop fails.
      rect(par("usr")[1], par("usr")[3], par("usr")[2], par("usr")[4],
           col = "gray90", border = NA)
      if (use_gis) {
        tryCatch({
          map_view <- terra::crop(
            gis_rast, terra::ext(x_min, x_max, y_min, y_max), snap = "out"
          )
          terra::plotRGB(map_view, add = TRUE, mar = NA, axes = FALSE)
        }, error = function(e) {
          warning(sprintf("GIS background unavailable at Tick %d: %s", tick, conditionMessage(e)))
        })
      }
      
      # Keep the original per-state dot sizes and drawing order.
      for (col in DISPLAY_TREE_COLORS) {
        if (col == "removed") {
          idx <- which(removed_flag)
          draw_col <- "black"
        } else {
          idx <- which(tree_colors == col & !removed_flag)
          draw_col <- switch(col,
                             green = "#228B22",
                             red = "#CD2626",
                             col)
        }
        if (length(idx) > 0L) {
          points(tree_x[idx], tree_y[idx], pch = 16, col = draw_col,
                 cex = CONFIG$SNAPSHOT_BASE_SIZE)
        }
      }
      
      # Enlarge only still-red, nonremoved trees on their infestation tick.
      if ("red" %in% DISPLAY_TREE_COLORS) {
        new_infest_idx <- if (tick == 0L) {
          which(tree_colors == "red" & !removed_flag)
        } else {
          which(tree_colors == "red" & !is.na(infestation_tick) &
                  infestation_tick == tick & !removed_flag)
        }
        if (length(new_infest_idx) > 0L) {
          points(tree_x[new_infest_idx], tree_y[new_infest_idx],
                 pch = 16, col = "#CD2626", cex = CONFIG$SNAPSHOT_NEW_INFEST_SIZE)
        }
      }
      
      if (use_gis && !is.null(GIS_CREDIT)) {
        mtext(GIS_CREDIT, side = 1, line = 3.8, adj = 1, cex = 0.55)
      }
    }, error = function(e) {
      warning(sprintf("Error in save_frame at Tick %d: %s", tick, conditionMessage(e)))
    })
  }
  
  ################################################################################################################
  ############ The Go Function ############################################################################
  ################################################################################################################
  
  go <- function(
    trees,
    world_bounds,
    proximity_idx,
    short_idx,
    detect_idx,
    current_loop      = 1L,
    current_detection = CONFIG$DETECTION_COUNT,
    current_removal   = CONFIG$REMOVAL_COUNT
  ) {
    
    ### === Initialize Tracking Structures === ###
    simulation_summary <- data.frame(
      Tick                = 0:MAX_TICKS,
      Red                 = integer(MAX_TICKS + 1),
      Green               = integer(MAX_TICKS + 1),
      Purple              = integer(MAX_TICKS + 1),
      Removed_Red         = integer(MAX_TICKS + 1),
      Removed_Green       = integer(MAX_TICKS + 1),
      Removed_Purple      = integer(MAX_TICKS + 1),
      Removed_Total       = integer(MAX_TICKS + 1),
      Detected_Total      = integer(MAX_TICKS + 1),
      Detected_Uninfested = integer(MAX_TICKS + 1),
      Newly_Infested      = integer(MAX_TICKS + 1),
      stringsAsFactors    = FALSE
    )
    
    ### === Initial Tracking === ###
    infested_tree_df       <- data.frame()
    removed_idx            <- integer(0)
    detection_removal_set  <- list()
    newly_infested_idx     <- integer(0)
    
    cumulative_detected_infested_per_tick <- integer(MAX_TICKS + 1)
    cumulative_removed_trees_per_tick     <- integer(MAX_TICKS + 1)
    
    n_red    <- trees[color == "red", .N]
    n_green  <- trees[color == "green", .N]
    n_purple <- trees[color == "purple", .N]
    
    simulation_summary[1, ] <- list(
      Tick                = 0,
      Red                 = n_red,
      Green               = n_green,
      Purple              = n_purple,
      Removed_Red         = 0,
      Removed_Green       = 0,
      Removed_Purple      = 0,
      Removed_Total       = 0,
      Detected_Total      = 0,
      Detected_Uninfested = 0,
      Newly_Infested      = 0
    )
    
    cumulative_detected_infested_per_tick[1] <- 0L
    cumulative_removed_trees_per_tick[1]     <- 0L
    
    if (isTRUE(CONFIG$SNAPSHOT)) {
      save_frame(world_bounds, trees, 0, output_folder)
    }
    
    ### === Main Simulation Loop === ###
    for (tick in 1:MAX_TICKS) {
      
      removed_red_tree_count         <- 0
      removed_green_tree_count       <- 0
      removed_purple_tree_count      <- 0
      removed_trees                  <- 0
      detected_trees_count           <- 0
      detected_uninfested_tree_count <- 0
      newly_infested_tree_count      <- 0
      
      ######## STEP 1: Risk List Construction ########
      risk_idx <- if (tick == 1) {
        risk_list_idx(trees, short_idx, removed_idx, tick = tick, gen_time = CONFIG$GENERATION_TIME)
      } else {
        risk_list_idx(
          trees, short_idx, removed_idx, tick = tick, gen_time = CONFIG$GENERATION_TIME,
          previous_risk_idx = risk_idx, new_infest_idx = newly_infested_idx
        )
      }
      
      ######## STEP 2a: Infestation Spread ########
      if (length(risk_idx) > 0) {
        inf_res <- infest_trees(trees, risk_idx, tick, proximity_idx, short_idx)
        trees   <- inf_res$trees
        newly_infested_ids <- inf_res$newly_infested_ids
        newly_infested_tree_count <- length(newly_infested_ids)
        
        newly_infested_idx <- trees[TreeID %in% newly_infested_ids, which = TRUE]
        
        if (newly_infested_tree_count > 0) {
          n_red   <- n_red   + newly_infested_tree_count
          n_green <- n_green - newly_infested_tree_count
          if (isTRUE(CONFIG$LOG_INFESTED_RECORDS) &&
              nrow(inf_res$newly_infested_rows) > 0) {
            infested_tree_df <- rbind(infested_tree_df, inf_res$newly_infested_rows)
          }
        }
      } else {
        newly_infested_ids <- character(0)
        newly_infested_idx <- integer(0)
      }
      
      ######## STEP 2b: Survey Events and Detection ########
      det_res                        <- detect_trees(trees, detect_idx, tick, current_detection)
      trees                          <- det_res$trees
      turned_purple_idx              <- det_res$turned_purple_idx
      detected_trees_count           <- det_res$detected_trees_count
      detected_uninfested_tree_count <- det_res$detected_uninfested_tree_count
      
      purpled <- length(turned_purple_idx)
      if (purpled > 0) {
        n_purple <- n_purple + purpled
        n_red    <- n_red    - purpled
      }
      
      detection_removal_set <- if (tick == 1) {
        det_res$detection_removal_groups
      } else {
        c(detection_removal_set, det_res$detection_removal_groups)
      }
      
      ######## STEP 2c: Tree Removal ########
      rem_res <- remove_trees(
        trees, proximity_idx, short_idx, tick,
        current_removal, detection_removal_set, removed_idx
      )
      trees                 <- rem_res$trees
      removed_idx           <- rem_res$removed_idx
      detection_removal_set <- rem_res$detection_removal_set
      
      removed_red_tree_count    <- rem_res$removed_red_tree_count
      removed_green_tree_count  <- rem_res$removed_green_tree_count
      removed_purple_tree_count <- rem_res$removed_purple_tree_count
      removed_trees             <- rem_res$removed_trees
      
      n_red    <- n_red    - removed_red_tree_count
      n_green  <- n_green  - removed_green_tree_count
      n_purple <- n_purple - removed_purple_tree_count
      
      ######## STEP 2d: Update cumulative vectors ########
      cumulative_detected_infested_per_tick[tick + 1] <-
        cumulative_detected_infested_per_tick[tick] + detected_trees_count
      
      cumulative_removed_trees_per_tick[tick + 1] <-
        cumulative_removed_trees_per_tick[tick] + removed_trees
      
      if (isTRUE(CONFIG$SNAPSHOT)) {
        save_frame(world_bounds, trees, tick, output_folder)
      }
      
      ######## STEP 3: Log Tick Summary ########
      simulation_summary[tick + 1, ] <- list(
        Tick = tick,
        Red = n_red,
        Green = n_green,
        Purple = n_purple,
        Removed_Red = removed_red_tree_count,
        Removed_Green = removed_green_tree_count,
        Removed_Purple = removed_purple_tree_count,
        Removed_Total = removed_trees,
        Detected_Total = detected_trees_count,
        Detected_Uninfested = detected_uninfested_tree_count,
        Newly_Infested = newly_infested_tree_count
      )
      
    }
    
    infested_tree_records <- as.data.table(infested_tree_df)
    return(list(
      simulation_summary                    = simulation_summary,
      infested_tree_records                 = infested_tree_records,
      cumulative_detected_infested_per_tick = cumulative_detected_infested_per_tick,
      cumulative_removed_trees_per_tick     = cumulative_removed_trees_per_tick
    ))
  }
  
  ################################################################################################################
  ############ Running the Sim ###########################################################################################
  ################################################################################################################
  
  results <- go(trees, world_bounds, proximity_idx, short_idx, detect_idx,
                current_loop = 1, current_detection = CONFIG$DETECTION_COUNT,
                current_removal = CONFIG$REMOVAL_COUNT)
  
  simulation_summary    <- results$simulation_summary
  infested_tree_records <- results$infested_tree_records
  cumulative_detected_infested_per_tick <- results$cumulative_detected_infested_per_tick
  cumulative_removed_trees_per_tick     <- results$cumulative_removed_trees_per_tick
  
  # Build per‐tree handling record
  tree_handling_record <- trees[, .(
    TreeID,
    x                = xcor,
    y                = ycor,
    Infested         = Infested,
    Infestation_Tick = Infested_Tick,
    Detected         = !is.na(Detection_Tick),
    Detection_Tick   = Detection_Tick,
    Removed          = removed,
    Removal_Tick     = Removal_Tick
  )]
  
  # If logging infestation details, merge those in
  if (isTRUE(CONFIG$LOG_INFESTED_RECORDS) &&
      nrow(infested_tree_records) > 0 &&
      all(c("TreeID","min_dist","distance_effect","sp_score","sp_effect",
            "dbh","dbh_effect","infest_prob") %in% names(infested_tree_records))) {
    
    infest_metrics <- infested_tree_records[, .(
      TreeID,
      min_dist,
      distance_effect,
      sp_score,
      sp_effect,
      dbh,
      dbh_effect,
      infest_prob
    )]
    
    tree_handling_record <- merge(
      tree_handling_record,
      infest_metrics,
      by    = "TreeID",
      all.x = TRUE
    )
  }
  
  ################################################################################################################
  ############ Save Infested Tree Locations by Year RDS ##########################################################
  ################################################################################################################
  
  if (isTRUE(CONFIG$LOG_INFESTED_RECORDS) &&
      isTRUE(CONFIG$SAVE_INFESTED_TREE_LOCATIONS_RDS)) {
    
    infested_location_rds_path <- file.path(
      output_folder,
      add_prefix(paste0(STATECALL, "_infested_tree_locations_by_year.rds"))
    )
    
    if (!is.null(infested_tree_records) && nrow(infested_tree_records) > 0) {
      
      # Pull x/y coordinates from the final tree table.
      tree_locations <- trees[, .(
        TreeID,
        x = xcor,
        y = ycor
      )]
      
      # Use the infestation records as the source of which trees became infested and when.
      infested_tree_locations_by_year <- merge(
        infested_tree_records[, .(
          TreeID,
          Infestation_Year = Infestation_Tick
        )],
        tree_locations,
        by    = "TreeID",
        all.x = TRUE
      )
      
      data.table::setcolorder(
        infested_tree_locations_by_year,
        c("TreeID", "x", "y", "Infestation_Year")
      )
      
      data.table::setorder(
        infested_tree_locations_by_year,
        Infestation_Year,
        TreeID
      )
      
    } else {
      
      infested_tree_locations_by_year <- data.table::data.table(
        TreeID           = integer(),
        x                = numeric(),
        y                = numeric(),
        Infestation_Year = integer()
      )
    }
    
    saveRDS(infested_tree_locations_by_year, infested_location_rds_path)
    cat("Infested tree location/year records saved to RDS:", infested_location_rds_path, "\n")
  }
  
  ################################################################################################################
  ############ Organize Data (Non-Parallel Version) ##############################################################
  ################################################################################################################
  
  # Convert to data.table and tag with single simulation ID
  combined_simulation_data <- as.data.table(simulation_summary)[
    , Simulation_ID := 1L
  ][
    , `:=`(
      Cumulative_Removed_Purple = cumsum(Removed_Purple),
      Cumulative_Removed_Red    = cumsum(Removed_Red),
      Cumulative_Removed_Total  = cumsum(Removed_Total),
      Cumulative_Purple         = cumsum(Removed_Purple) + Purple,  # Total purple presence
      Green_Red_Sum             = Green + Red
    )
  ]
  
  # Compute Averages (generalizes to multi‐run)
  average_results <- combined_simulation_data[, .(
    Red                       = mean(Red),
    Green                     = mean(Green),
    Purple                    = mean(Purple),
    Removed_Red               = mean(Removed_Red),
    Removed_Green             = mean(Removed_Green),
    Removed_Purple            = mean(Removed_Purple),
    Removed_Total             = mean(Removed_Total),
    Detected_Total            = mean(Detected_Total),
    Detected_Uninfested       = mean(Detected_Uninfested),
    Cumulative_Removed_Purple = mean(Cumulative_Removed_Purple),
    Cumulative_Removed_Red    = mean(Cumulative_Removed_Red),
    Cumulative_Removed_Total  = mean(Cumulative_Removed_Total),
    Cumulative_Purple         = mean(Cumulative_Purple),
    Green_Red_Sum             = mean(Green_Red_Sum)
  ), by = Tick]
  
  ################################################################################################################
  ############ Save Results #######################################################################################
  ################################################################################################################
  
  # Save simulation summary (non-parallel)
  if (isTRUE(CONFIG$SAVE_SUMMARY_CSV)) {
    
    out_csv <- file.path(
      output_folder,
      add_prefix(paste0(STATECALL, "_combined_simulation_results.csv"))
    )
    
    data.table::fwrite(combined_simulation_data, out_csv)
    cat("Combined simulation saved to CSV:", out_csv, "\n")
    
  }
  
  # Save infestation event logs (non-parallel)
  if (isTRUE(CONFIG$LOG_INFESTED_RECORDS)) {
    
    if (isTRUE(CONFIG$SAVE_INFESTED_CSV)) {
      infested_csv_path <- file.path(
        output_folder,
        add_prefix(paste0(STATECALL, "_infested_tree_records.csv"))
      )
      
      data.table::fwrite(infested_tree_records, infested_csv_path)
      cat("Infested-tree records saved to CSV:", infested_csv_path, "\n")
    }
    
  } else {
    cat("LOG_INFESTED_RECORDS = FALSE; skipping infested-tree record save.\n")
  }
  
  ################################################################################################################
  ############ Save Configuration and Sheets #################################################################################
  ################################################################################################################
  
  flatten_config <- function(cfg, parent = NULL) {
    res <- data.frame(Setting = character(), Value = character(), stringsAsFactors = FALSE)
    
    for (nm in names(cfg)) {
      full_nm <- if (is.null(parent)) nm else paste(parent, nm, sep = ".")
      val     <- cfg[[nm]]
      
      if (is.list(val) && !is.atomic(val)) {
        res <- rbind(res, flatten_config(val, full_nm))
      } else {
        val_str <- if (length(val) > 1) paste(val, collapse = ", ") else as.character(val)
        res <- rbind(
          res,
          data.frame(Setting = full_nm, Value = val_str, stringsAsFactors = FALSE)
        )
      }
    }
    
    return(res)
  }
  
  config_df       <- flatten_config(CONFIG)
  config_csv_path <- file.path(
    output_folder,
    add_prefix(paste0(STATECALL, "_simulation_config_log.csv"))
  )
  fwrite(config_df, config_csv_path)
  cat("Configuration log saved to:", config_csv_path, "\n")
  
  # ——— Write All Outputs to a Single Excel Workbook ———
  if (isTRUE(CONFIG$SAVE_EXCEL_WORKBOOK)) {
    
    if (!requireNamespace("openxlsx", quietly = TRUE)) {
      install.packages("openxlsx", repos = "https://cran.r-project.org")
    }
    
    wb <- createWorkbook()
    
    addWorksheet(wb, "SimulationSummary")
    writeData(wb, "SimulationSummary", combined_simulation_data)
    
    if (isTRUE(CONFIG$LOG_INFESTED_RECORDS) &&
        nrow(infested_tree_records) > 0) {
      addWorksheet(wb, "InfestedRecords")
      writeData(wb, "InfestedRecords", infested_tree_records)
    }
    
    addWorksheet(wb, "Config")
    writeData(wb, "Config", config_df)
    
    
    addWorksheet(wb, "TreeHandlingRecord")
    writeData(wb, "TreeHandlingRecord", tree_handling_record)
    
    excel_path <- file.path(
      output_folder,
      add_prefix(paste0(STATECALL, "_simulation_results.xlsx"))
    )
    saveWorkbook(wb, excel_path, overwrite = TRUE)
    cat("Excel workbook saved to:", excel_path, "\n")
  }
  
  ################################################################################################################
  ############ Generate and Save Plots ##########################################################################
  ################################################################################################################
  
  state_colors <- list(
    Red                     = "red",
    Green                   = "forestgreen",
    Purple                  = "purple",
    Removed_Red             = "red",
    Removed_Green           = "forestgreen",
    Removed_Purple          = "purple",
    Removed_Total           = "black",
    Cumulative_Purple       = "purple",
    Cumulative_Removed_Total= "black",
    Green_Red_Sum           = "forestgreen"
  )
  
  ######## Define Plotting Function ##############################################################################
  plot_simulation_results <- function(combined_data, average_data, state, color, label) {
    ggplot() +
      
      ######## Plot All Individual Simulations in Grey ##########################################################
    geom_line(
      data = combined_data,
      aes(x = Tick, y = .data[[state]], group = Simulation_ID),
      color = "grey70", size = 0.7, alpha = 0.6
    ) +
      
      ######## Overlay Average Simulation Line in Color #########################################################
    geom_line(
      data = average_data,
      aes(x = Tick, y = .data[[state]]),
      color = color, size = 1.5
    ) +
      
      ######## Customize Labels and Appearance ##################################################################
    labs(
      title = label,
      x = "Simulation Time (Ticks)",
      y = "Tree Count"
    ) +
      theme_minimal(base_size = 14) +
      theme(
        plot.title = element_text(face = "bold", size = 16),
        legend.position = "none",
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(color = "black")
      )
  }
  
  if (isTRUE(CONFIG$SAVE_PLOTS_PDF)) {
    pdf_output_path <- file.path(
      output_folder,
      add_prefix(paste0(STATECALL, "_simulation_plots.pdf"))
    )
    pdf(file = pdf_output_path, width = 8, height = 6)
    
    # === Generate All Standard Plots (must use print()) ===
    print(plot_simulation_results(combined_simulation_data, average_results,
                                  "Red", state_colors$Red, "Undetected Infested Trees"))
    print(plot_simulation_results(combined_simulation_data, average_results,
                                  "Green", state_colors$Green, "Uninfested Trees"))
    print(plot_simulation_results(combined_simulation_data, average_results,
                                  "Purple", state_colors$Purple, "Detected Infested Trees"))
    print(plot_simulation_results(combined_simulation_data, average_results,
                                  "Removed_Red", state_colors$Removed_Red, "Removed Undetected Infested Trees"))
    print(plot_simulation_results(combined_simulation_data, average_results,
                                  "Removed_Green", state_colors$Removed_Green, "Removed Uninfested Trees"))
    print(plot_simulation_results(combined_simulation_data, average_results,
                                  "Removed_Purple", state_colors$Removed_Purple, "Removed Detected Infested Trees"))
    print(plot_simulation_results(combined_simulation_data, average_results,
                                  "Removed_Total", state_colors$Removed_Total, "Total Removed Trees"))
    print(plot_simulation_results(combined_simulation_data, average_results,
                                  "Cumulative_Purple", state_colors$Cumulative_Purple, "Cumulative Detected Infested Trees"))
    print(plot_simulation_results(combined_simulation_data, average_results,
                                  "Cumulative_Removed_Total", state_colors$Cumulative_Removed_Total, "Cumulative Removed Trees"))
    print(plot_simulation_results(combined_simulation_data, average_results,
                                  "Green_Red_Sum", state_colors$Green_Red_Sum, "Uninfested and Undetected Infested Trees"))
    
    dev.off()
    cat("All plots saved to:", pdf_output_path, "\n")
  }
  
  ################################################################################################################
  ############ Measure Runtime ###################################################################################
  ################################################################################################################
  
  if (exists("start_time")) {
    end_time <- Sys.time()
    cat(sprintf("Total runtime: %.2f seconds\n", as.numeric(end_time - start_time, units = "secs")))
  } else {
    cat("Start time not set. Skipping runtime measurement.\n")
  }
  
}