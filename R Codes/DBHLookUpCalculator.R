
# Read config to determine whether to load an existing DBH analysis or calculate a new one
RECALCULATE_DBH_LOOKUP        <- isTRUE(get0("RECALCULATE_DBH_LOOKUP",        ifnotfound = FALSE))
USE_DIFFERENT_STATE_SELECTION <- isTRUE(get0("USE_DIFFERENT_STATE_SELECTION", ifnotfound = FALSE))
STATECALL_DBH_LOOKUP <- get0("STATECALL_DBH_LOOKUP", ifnotfound = STATECALL)
LOAD_STATE <- if (USE_DIFFERENT_STATE_SELECTION && !RECALCULATE_DBH_LOOKUP) STATECALL_DBH_LOOKUP else STATECALL

# Paths and loading precomputed analyses
csv_path_load <- file.path(output_folder, sprintf("%s_DBH_Lookup.csv", LOAD_STATE))
rds_path_load <- sub("\\.csv$", ".rds", csv_path_load)
csv_path <- file.path(output_folder, sprintf("%s_DBH_Lookup.csv", STATECALL))
rds_path <- sub("\\.csv$", ".rds", csv_path)

SHOULD_RECALC <- TRUE
if (!RECALCULATE_DBH_LOOKUP) {
  if (file.exists(rds_path_load)) {
    cat("Loading precomputed DBH infestation probability lookup from RDS:", rds_path_load, "\n")
    dbh_lookup <- readRDS(rds_path_load)
    SHOULD_RECALC <- FALSE
  } else if (file.exists(csv_path_load)) {
    cat("Loading precomputed DBH infestation probability lookup from CSV:", csv_path_load, "\n")
    dbh_lookup <- read.csv(csv_path_load)
    SHOULD_RECALC <- FALSE
  } else {
    cat("No precomputed DBH lookup found for state ", LOAD_STATE, ". Will recalculate...\n", sep = "")
  }
}

if (SHOULD_RECALC) {
  cat("Calculating DBH infestation probability lookup for state ", STATECALL, "...\n", sep = "")
  
  ################################################################################################################
  ############ Define Dataset and Preprocess ###################################################################
  ################################################################################################################
  
  # DBH lookup should always use the original BeetlesPresent column.
  if (!"BeetlesPresent" %in% names(data)) {
    stop("'BeetlesPresent' column not found; cannot calculate DBH lookup.")
  }
  
  data <- data %>%
    dplyr::filter(!is.na(DBH))
  
  ################################################################################################################
  ############ Calculate DBH Infestation Probability (p_DBH) ####################################################
  ################################################################################################################
  
  # 1. Separate infested (I) and uninfested (U) trees
  infested_df   <- data %>% dplyr::filter(BeetlesPresent == "yes")
  uninfested_df <- data %>% dplyr::filter(BeetlesPresent == "no")
  
  if (nrow(infested_df) < 2 || nrow(uninfested_df) < 2) {
    stop("Not enough data to perform density estimation.")
  }
  
  # 2. Calculate smoothed DBH density distributions for infested and uninfested trees
  bandwidth <- 1
  
  infested_density   <- density(infested_df$DBH, from = 0, to = 100, bw = bandwidth, n = 512)
  uninfested_density <- density(uninfested_df$DBH, from = 0, to = 100, bw = bandwidth, n = 512)
  
  pdf_diff_df <- data.frame(
    DBH = infested_density$x,
    Infested_PDF = infested_density$y,
    Uninfested_PDF = uninfested_density$y
  )
  
  pdf(file = file.path(output_folder, sprintf("%s_DBH_Analysis_Plots.pdf", STATECALL)),
      width = 10, height = 7)
  
  print(
    ggplot(pdf_diff_df, aes(x = DBH)) +
      geom_line(aes(y = Infested_PDF), color = "firebrick", linewidth = 1.3) +
      geom_line(aes(y = Uninfested_PDF), color = "forestgreen", linewidth = 1.3) +
      labs(title = "PDF of Infested vs Uninfested Tree DBH", x = "DBH (cm)", y = "Density") +
      theme_minimal(base_size = 14)
  )
  
  # 3. Divide DBH values into bins of width 5 cm
  bin_width <- 5
  max_DBH   <- 120
  
  data <- data %>%
    dplyr::mutate(DBH_bin = cut(DBH, breaks = seq(0, max_DBH, by = bin_width), right = FALSE))
  
  all_bins <- levels(data$DBH_bin)
  
  # Preserve original counts, including observations with NA DBH bins
  bin_df <- data %>%
    dplyr::count(BeetlesPresent, DBH_bin, name = "n") %>%
    tidyr::complete(BeetlesPresent, DBH_bin = all_bins, fill = list(n = 0)) %>%
    dplyr::group_by(BeetlesPresent) %>%
    dplyr::mutate(Proportion = n / sum(n)) %>%
    dplyr::ungroup()
  
  print(
    ggplot(bin_df, aes(x = DBH_bin, y = Proportion, fill = BeetlesPresent)) +
      geom_col(position = "dodge", color = "black") +
      scale_fill_manual(values = c("yes" = "firebrick", "no" = "forestgreen")) +
      labs(
        title = "Proportion of Trees by DBH Bin and Infestation Status",
        x = "DBH Bin (cm)", y = "Proportion within Group", fill = "Infested"
      ) +
      theme_minimal(base_size = 14) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
  )
  
  # 4. Calculate the proportions of infested and uninfested trees in each DBH bin and compute p_DBH
  dbh_lookup <- bin_df %>%
    dplyr::select(BeetlesPresent, DBH_bin, Proportion) %>%
    tidyr::pivot_wider(
      names_from = BeetlesPresent,
      values_from = Proportion,
      values_fill = 0
    ) %>%
    dplyr::mutate(
      DBH_center = as.numeric(sub("^\\[(\\d+(?:\\.\\d+)?),.*", "\\1", DBH_bin)) + bin_width / 2,
      
      P_Infested_Binned = pmin(pmax(0.5 + yes - no, 0), 1)
    ) %>%
    dplyr::select(DBH_center, P_Infested_Binned)
  
  print(
    ggplot(dbh_lookup, aes(x = DBH_center, y = P_Infested_Binned - 0.5)) +
      geom_col(fill = "blue") +
      geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
      labs(
        title = "Difference from 0.5 by DBH Bin",
        x = "DBH Center (cm)", y = "Infestation Score - 0.5"
      ) +
      theme_minimal(base_size = 14)
  )
  
  print(
    ggplot(dbh_lookup, aes(x = DBH_center, y = P_Infested_Binned)) +
      geom_col(fill = "blue") +
      geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray50") +
      labs(
        title = "Probability-Like Infestation Score by DBH Bin",
        subtitle = "Centered at 0.5 (Equal Baseline Score)",
        x = "DBH Center (cm)", y = "Infestation Score"
      ) +
      theme_minimal(base_size = 14)
  )
  
  dev.off()
  
  write.csv(dbh_lookup, csv_path, row.names = FALSE)
  cat("Saved DBH infestation probability lookup CSV to:", csv_path, "\n")
  
  saveRDS(dbh_lookup, rds_path)
  cat("Saved DBH infestation probability lookup RDS to:", rds_path, "\n")
  
}
