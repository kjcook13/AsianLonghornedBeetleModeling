
# Load an existing SPscore analysis or calculate a new one
RECALCULATE_SP_LOOKUP         <- isTRUE(get0("RECALCULATE_SP_LOOKUP",         ifnotfound = FALSE))
USE_DIFFERENT_STATE_SELECTION <- isTRUE(get0("USE_DIFFERENT_STATE_SELECTION", ifnotfound = FALSE))
STATECALL_SP_LOOKUP           <- get0("STATECALL_SP_LOOKUP", ifnotfound = STATECALL)
LOAD_STATE <- if (USE_DIFFERENT_STATE_SELECTION && !RECALCULATE_SP_LOOKUP) STATECALL_SP_LOOKUP else STATECALL

# Paths for loading and saving source pressure probability (p_SP) tables
lookup_csv_load <- file.path(output_folder, paste0(LOAD_STATE, "_SP_Lookup.csv"))
lookup_rds_load <- sub("\\.csv$", ".rds", lookup_csv_load)
lookup_csv <- file.path(output_folder, paste0(STATECALL, "_SP_Lookup.csv"))
lookup_rds <- sub("\\.csv$", ".rds", lookup_csv)

SHOULD_RECALC <- TRUE
if (!RECALCULATE_SP_LOOKUP) {
  if (file.exists(lookup_rds_load)) {
    lookup_table <- readRDS(lookup_rds_load)
    message("Loaded existing source pressure probability (p_SP) table from: ", lookup_rds_load)
    sp_lookup <- lookup_table
    SHOULD_RECALC <- FALSE
  } else if (file.exists(lookup_csv_load)) {
    lookup_table <- read.csv(lookup_csv_load)
    message("Loaded existing source pressure probability (p_SP) table from: ", lookup_csv_load)
    sp_lookup <- lookup_table
    SHOULD_RECALC <- FALSE
  } else {
    message("No existing source pressure probability (p_SP) table found for state ", LOAD_STATE,
            ". Recalculating for state ", STATECALL)
  }
}

if (SHOULD_RECALC) {
  
  ################################################################################################################
  ############ Load Lambda Cell Grid ###########################################################################
  ################################################################################################################
  
  # Load the lambda analysis of infested trees by subregion
  cells_rds_path <- file.path(output_folder, paste0(STATECALL, "_Lambda_Cells.rds"))
  
  if (!file.exists(cells_rds_path)) {
    stop("Cell grid file not found at: ", cells_rds_path)
  }
  
  cell_grid <- readRDS(cells_rds_path)
  message("Loaded lambda subregions (", nrow(cell_grid), " rows) from: ", cells_rds_path)
  
  ################################################################################################################
  ############ Calculate Strength Coefficient and Lambda Strength ###############################################
  ################################################################################################################
  
  # 1. Select infestation counts
  if (!"count" %in% colnames(cell_grid)) {
    stop("Required column missing in cell_grid: count")
  }
  
  metric_vals <- cell_grid$count
  
  # 2. Normalize infestation counts
  rng <- range(metric_vals, na.rm = TRUE)
  den <- rng[2] - rng[1]
  
  cell_grid$strength <- if (is.finite(den) && den > 0) {
    (metric_vals - rng[1]) / den
  } else {
    0
  }
  
  # 3. Calculate Lambda strength
  cell_grid$lambda_strength <- metric_vals ^ cell_grid$strength
  
  ################################################################################################################
  ############ Identify Neighboring Subregions #################################################################
  ################################################################################################################
  
  # 1. Convert cell grid to data.table
  cell_dt <- as.data.table(cell_grid)
  
  # 2. Define eight neighboring positions
  offsets <- CJ(dr = -1:1, dc = -1:1)[!(dr == 0 & dc == 0)]
  
  # 3. Expand cells to neighboring positions
  nbrs_expanded <- cell_dt[, .(cell, row, col)][
    , .(
      origin_cell = cell,
      nbr_row = row + offsets$dr,
      nbr_col = col + offsets$dc
    ),
    by = .(cell, row, col)
  ]
  
  # 4. Match neighboring positions to existing cells
  nbrs <- merge(
    nbrs_expanded,
    cell_dt[, .(cell_nbr = cell, row, col)],
    by.x = c("nbr_row", "nbr_col"),
    by.y = c("row", "col"),
    all.x = TRUE
  )
  
  nbrs <- nbrs[!is.na(cell_nbr)]
  
  # 5. Assign neighbor indices
  nbrs[, neigh_id := seq_len(.N), by = origin_cell]
  
  # 6. Create neighbor columns
  nbrs_wide <- dcast(
    nbrs,
    origin_cell ~ neigh_id,
    value.var = "cell_nbr",
    fill = NA_integer_
  )
  
  setnames(
    nbrs_wide,
    old = names(nbrs_wide)[-1],
    new = paste0("neighbor_", seq_len(ncol(nbrs_wide) - 1))
  )
  
  # 7. Add neighbor columns to cell grid
  cell_dt <- merge(
    cell_dt,
    nbrs_wide,
    by.x = "cell",
    by.y = "origin_cell",
    all.x = TRUE
  )
  
  ################################################################################################################
  ############ Calculate SPScore ###############################################################################
  ################################################################################################################
  
  # 1. Retrieve lambda_strength for each neighboring subregion
  for (i in seq_len(8)) {
    nbcol <- paste0("neighbor_", i)
    strcol <- paste0(nbcol, "_strength")
    
    cell_dt[, (strcol) := cell_dt[match(get(nbcol), cell), lambda_strength]]
  }
  
  # 2. Calculate SPscore from the focal subregion and its neighbors
  strength_cols <- paste0("neighbor_", 1:8, "_strength")
  
  cell_dt[, SPScore := fifelse(
    lambda_strength <= 1,
    0,
    2 * lambda_strength + rowSums(.SD, na.rm = TRUE)
  ), .SDcols = strength_cols]
  
  ################################################################################################################
  ############ Save Lambda and SPScore Dataset ##################################################################
  ################################################################################################################
  
  # 1. Prepare dataset
  lambda_dt <- copy(cell_dt)
  lambda <- as.data.frame(lambda_dt)
  
  # 2. Save dataset
  output_file <- file.path(output_folder, paste0(STATECALL, "_lambda_with_SPScore.rds"))
  saveRDS(lambda, file = output_file)
  
  cat("Saved lambda and SPscore values to:", output_file, "\n")
  
  # 3. Reload saved dataset
  lambda <- readRDS(output_file)
  
  ################################################################################################################
  ############ Match Lambda Cells to Raster ####################################################################
  ################################################################################################################
  
  # 1. Create raster from lambda cell boundaries
  r <- raster(
    nrows = max(lambda$row),
    ncols = max(lambda$col),
    xmn = min(lambda$xmin),
    xmx = max(lambda$xmax),
    ymn = min(lambda$ymin),
    ymx = max(lambda$ymax),
    crs = "+proj=merc +lon_0=0 +datum=WGS84"
  )
  
  # 2. Assign raster cell IDs
  r[] <- seq_len(raster::ncell(r))
  
  # 3. Match Lambda cell IDs to raster indexing
  lambda$cell <- raster::cellFromRowCol(
    r,
    row = lambda$row,
    col = lambda$col
  )
  
  # 4. Verify cell coverage
  n_cells <- raster::ncell(r)
  unique_cells <- length(unique(lambda$cell))
  
  cat("Raster cell coverage:", unique_cells, "of", n_cells, "cells\n")
  
  ################################################################################################################
  ############ Assign Trees to Raster Cells ####################################################################
  ################################################################################################################
  
  # 1. Convert tree coordinates to spatial points
  sp_trees <- data
  coordinates(sp_trees) <- ~ x + y
  
  # 2. Assign raster projection
  proj4string(sp_trees) <- proj4string(r)
  
  # 3. Extract raster cell IDs for trees
  cell_ids <- raster::extract(r, sp_trees)
  
  cat("Trees not assigned to a subregion:", sum(is.na(cell_ids)), "\n")
  
  # 4. Attach cell IDs to tree data
  data$cell_id <- cell_ids
  
  ################################################################################################################
  ############ Add Lambda and SPScore Attributes to Trees #######################################################
  ################################################################################################################
  
  # 1. Select Lambda attributes
  lambda_cols <- lambda[, c(
    "cell", "count", "SPScore", "strength", "lambda_strength"
  )]
  
  # 2. Match Lambda attributes to trees
  final_data <- merge(
    x = data,
    y = lambda_cols,
    by.x = "cell_id",
    by.y = "cell",
    all.x = TRUE
  )
  
  ################################################################################################################
  ############ Save Tree-Level Dataset #########################################################################
  ################################################################################################################
  
  # 1. Convert dataset for efficient writing
  if (!inherits(final_data, "data.table")) {
    final_data <- as.data.table(final_data)
  }
  
  # 2. Define output paths
  csv_out <- file.path(output_folder, paste0(STATECALL, "_final_matched_points_with_attributes.csv"))
  rds_out <- file.path(output_folder, paste0(STATECALL, "_final_matched_points_with_attributes.rds"))
  
  # 3. Save CSV
  fwrite(final_data, csv_out)
  
  if (file.exists(csv_out)) {
    cat("Tree data with SPscore saved (CSV):", csv_out, "\n")
  } else {
    stop("Failed to save CSV at: ", csv_out)
  }
  
  # 4. Save RDS
  saveRDS(final_data, rds_out)
  
  if (file.exists(rds_out)) {
    cat("Tree data with SPscore saved (RDS):", rds_out, "\n")
  } else {
    stop("Failed to save RDS at: ", rds_out)
  }
  
  ################################################################################################################
  ############ Prepare SPScore Dataset #########################################################################
  ################################################################################################################
  
  # 1. Load tree-level dataset
  treedata <- read_csv(csv_out)
  
  # 2. Select SPScore metric
  SPSCORE_MODE <- "SPScore_minus_9"  # Options: "SPScore", "count", "SPScore_minus_9"
  
  treedata_clean <- treedata %>%
    mutate(
      BeetlesPresent_binary = if_else(BeetlesPresent == "yes", 1L, 0L),
      SPScore = case_when(
        SPSCORE_MODE == "count"           ~ .data$count,
        SPSCORE_MODE == "SPScore_minus_9" ~ .data$SPScore - 10,
        TRUE                              ~ .data$SPScore
      )
    ) %>%
    filter(!is.na(SPScore), !is.na(BeetlesPresent_binary))
  
  # 3. Prepare infestation labels and valid SPScore values
  data_bins <- treedata_clean %>%
    rename(label = BeetlesPresent) %>%
    mutate(label = if_else(label == "yes", "yes", "no")) %>%
    filter(!is.na(label), !is.na(SPScore)) %>%
    filter(SPScore > 1)
  
  ################################################################################################################
  ############ Calculate Source Pressure Probability (p_SP) #####################################################
  ################################################################################################################
  
  # 1. Bin SPScore values
  bin_width <- 2
  max_sp <- 100
  
  data_bins <- data_bins %>%
    mutate(
      SPScore_bin = cut(
        SPScore,
        breaks = seq(0, max_sp, by = bin_width),
        right = FALSE
      )
    ) %>%
    filter(!is.na(SPScore_bin))
  
  all_bins <- levels(data_bins$SPScore_bin)
  
  # 2. Calculate proportions within each infestation group
  bin_df <- data_bins %>%
    dplyr::count(label, SPScore_bin, name = "n") %>%
    tidyr::complete(label, SPScore_bin = all_bins, fill = list(n = 0)) %>%
    dplyr::group_by(label) %>%
    dplyr::mutate(Proportion = n / sum(n)) %>%
    dplyr::ungroup()
  
  # 3. Construct lookup proportions
  bin_wide <- bin_df %>%
    dplyr::select(label, SPScore_bin, Proportion) %>%
    tidyr::pivot_wider(
      names_from = label,
      values_from = Proportion,
      values_fill = 0
    )
  
  # Ensure both infestation groups are represented
  for (col in c("yes", "no")) {
    if (!col %in% colnames(bin_wide)) {
      warning(sprintf("No '%s' column found; filling with 0", col))
      bin_wide[[col]] <- 0
    }
  }
  
  # 4. Calculate p_SP from the infested and uninfested proportions
  lookup_table <- bin_wide %>%
    mutate(
      SPScore_center = as.numeric(
        sub("^\\[(\\d+(?:\\.\\d+)?),.*", "\\1", SPScore_bin)
      ) + bin_width / 2,
      
      Difference = yes - no,
      P_raw = pmin(pmax(0.5 + Difference, 0), 1),
      empty_bin = (yes == 0 & no == 0),
      P_tmp = dplyr::if_else(empty_bin, NA_real_, P_raw)
    ) %>%
    dplyr::arrange(SPScore_center) %>%
    tidyr::fill(P_tmp, .direction = "down") %>%
    mutate(
      P_Infested_Binned = dplyr::if_else(
        is.na(P_tmp),
        0.5,
        P_tmp
      )
    ) %>%
    dplyr::select(SPScore_center, P_Infested_Binned)
  
  ################################################################################################################
  ############ Save Source Pressure Probability (p_SP) Table ####################################################
  ################################################################################################################
  
  write.csv(lookup_table, lookup_csv, row.names = FALSE)
  saveRDS(lookup_table, lookup_rds)
  
  sp_lookup <- lookup_table
  
  cat("Source pressure probability (p_SP) table saved to:\n")
  cat("  CSV:", lookup_csv, "\n")
  cat("  RDS:", lookup_rds, "\n")
  
  ################################################################################################################
  ############ Generate SPScore Analysis Plots ##################################################################
  ################################################################################################################
  
  # Open PDF for diagnostic plots
  pdf(
    file = file.path(output_folder, paste0(STATECALL, "_SPScore_Analysis_Plots.pdf")),
    width = 10,
    height = 7
  )
  
  # 1. Smoothed density comparison
  print(
    ggplot(data_bins, aes(x = SPScore, fill = label, color = label)) +
      geom_density(alpha = 0.4) +
      scale_fill_manual(values = c("yes" = "firebrick", "no" = "forestgreen")) +
      scale_color_manual(values = c("yes" = "firebrick", "no" = "forestgreen")) +
      labs(
        title = "Density of SPScore by Infestation Status",
        x = "SPScore", y = "Density", fill = "Infested", color = "Infested"
      ) +
      theme_minimal(base_size = 14)
  )
  
  # 2. Binned SPScore proportions
  print(
    ggplot(bin_df, aes(x = SPScore_bin, y = Proportion, fill = label)) +
      geom_col(position = "dodge", color = "black") +
      scale_fill_manual(values = c("yes" = "firebrick", "no" = "forestgreen")) +
      labs(
        title = "Proportion of Trees by SPScore Bin and Infestation Status",
        x = "SPScore Bin", y = "Proportion within Group", fill = "Infested"
      ) +
      theme_minimal(base_size = 14) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
  )
  
  # 3. Difference from baseline
  print(
    ggplot(lookup_table, aes(x = SPScore_center, y = P_Infested_Binned - 0.5)) +
      geom_col(fill = "blue") +
      geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
      labs(
        title = "Difference from 0.5 by SPScore Bin",
        x = "SPScore Center", y = "P(Infested) - 0.5"
      ) +
      theme_minimal(base_size = 14)
  )
  
  # 4. Final SPScore Infestation Lookup
  print(
    ggplot(lookup_table, aes(x = SPScore_center, y = P_Infested_Binned)) +
      geom_col(fill = "blue") +
      geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray50") +
      labs(
        title = "Probability-Like Infestation Score by SPScore Bin",
        subtitle = "Centered at 0.5 (Equal Likelihood)",
        x = "SPScore Center", y = "P(Infested | SPScore)"
      ) +
      theme_minimal(base_size = 14)
  )
  
  dev.off()
  
  cat("SPscore and source pressure probability plots saved to PDF in:",
      file.path(output_folder, paste0(STATECALL, "_SPScore_Analysis_Plots.pdf")), "\n")
  
}
