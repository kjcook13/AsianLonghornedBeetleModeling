
# Check if loading or recalculating the lambda analysis
RECALCULATE_SP_LOOKUP         <- isTRUE(get0("RECALCULATE_SP_LOOKUP",         ifnotfound = FALSE))
USE_DIFFERENT_STATE_SELECTION <- isTRUE(get0("USE_DIFFERENT_STATE_SELECTION", ifnotfound = FALSE))
STATECALL_SP_LOOKUP           <- get0("STATECALL_SP_LOOKUP", ifnotfound = STATECALL)
LOAD_STATE <- if (USE_DIFFERENT_STATE_SELECTION && !RECALCULATE_SP_LOOKUP) STATECALL_SP_LOOKUP else STATECALL

# Paths for loading and saving lambda cell grids
cells_rds_load <- file.path(output_folder, paste0(LOAD_STATE, "_Lambda_Cells.rds"))
cells_rds_save <- file.path(output_folder, paste0(STATECALL, "_Lambda_Cells.rds"))

cat(sprintf("Lambda analysis: LOAD_STATE=%s | RUN_STATE=%s | RECALCULATE=%s | FILE=%s\n",
            LOAD_STATE, STATECALL, as.character(RECALCULATE_SP_LOOKUP), basename(cells_rds_save)))

SHOULD_RECALC <- TRUE
if (!RECALCULATE_SP_LOOKUP) {
  if (file.exists(cells_rds_load)) {
    cell_grid <- readRDS(cells_rds_load)
    message("Loaded existing lambda cells from: ", cells_rds_load)
    SHOULD_RECALC <- FALSE
  } else {
    # Backward-compatible fallback for legacy Dahl-only files
    dahl_fallback <- file.path(output_folder, paste0(LOAD_STATE, "_Dahl_Cells.rds"))
    
    if (file.exists(dahl_fallback)) {
      cell_grid <- readRDS(dahl_fallback)
      message("Loaded legacy Dahl cells (fallback) from: ", dahl_fallback)
      SHOULD_RECALC <- FALSE
    } else {
      message("No saved lambda cells found for LOAD_STATE=", LOAD_STATE,
              ". Will recompute under RUN_STATE=", STATECALL)
    }
  }
}

if (!SHOULD_RECALC) {
  cat("Using loaded lambda cells. Skipping recomputation.\n")
  
} else {
  
  ################################################################################################################
  ############ Create Planar Point Pattern #####################################################################
  ################################################################################################################
  
  # 1. Define point coordinates and window
  message("Building planar point pattern")
  
  x_vals <- as.numeric(data$x)
  y_vals <- as.numeric(data$y)
  
  quad_size <- RADIUS2 * sqrt(pi)
  buffer <- quad_size
  
  x_range <- range(x_vals, na.rm = TRUE) + c(-buffer, +buffer)
  y_range <- range(y_vals, na.rm = TRUE) + c(-buffer, +buffer)
  
  win <- spatstat.geom::owin(
    xrange = x_range,
    yrange = y_range
  )
  
  message(
    "   Window defined: X from ", round(x_range[1], 3),
    " to ", round(x_range[2], 3),
    "; Y from ", round(y_range[1], 3),
    " to ", round(y_range[2], 3)
  )
  
  # 2. Create a point pattern using trees BeetlesPresent infested trees
  filtered_data <- data %>%
    dplyr::filter(BeetlesPresent == "yes")
  
  pp <- spatstat.geom::ppp(
    x      = as.numeric(filtered_data$x),
    y      = as.numeric(filtered_data$y),
    window = win
  )
  
  message("Point pattern created with ", spatstat.geom::npoints(pp), " infested trees")
  
  ################################################################################################################
  ############ Define Quadrats and Calculate Infestation Counts ################################################
  ################################################################################################################
  
  # 1. Define quadrat dimensions and boundaries
  message("Defining quadrats and computing cell boundaries")
  
  num_quads_x <- ceiling(diff(x_range) / quad_size)
  num_quads_y <- ceiling(diff(y_range) / quad_size)
  
  message("   Number of quadrats: X = ", num_quads_x, ", Y = ", num_quads_y)
  
  x_breaks <- x_range[1] + (0:num_quads_x) * quad_size
  y_breaks <- y_range[2] - (num_quads_y:0) * quad_size
  
  # 2. Count infested trees per quadrat
  Q <- spatstat.geom::quadratcount(
    pp,
    xbreaks = x_breaks,
    ybreaks = y_breaks
  )
  
  quad_counts <- as.numeric(t(Q))
  
  # 3. Construct cell grid with spatial coordinates and infestation counts
  cell_grid <- tibble::tibble(
    cell  = seq_along(quad_counts),
    count = quad_counts
  ) %>%
    dplyr::mutate(
      row = ceiling(cell / num_quads_x),
      col = ((cell - 1) %% num_quads_x) + 1,
      
      xmin = x_range[1] + (col - 1) * quad_size,
      xmax = xmin + quad_size,
      ymin = y_range[2] - row * quad_size,
      ymax = ymin + quad_size
    ) %>%
    dplyr::select(cell, col, row, count, xmin, xmax, ymin, ymax)
  
  ################################################################################################################
  ############ Save Lambda Cell Grid ###########################################################################
  ################################################################################################################
  
  saveRDS(cell_grid, cells_rds_save)
  message("Saved cell grid RDS to: ", cells_rds_save)
  
}
