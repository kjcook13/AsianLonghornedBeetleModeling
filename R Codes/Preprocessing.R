
################################################################################################################
############ Load Dataset ######################################################################################
################################################################################################################

data <- readr::read_csv(dataset_path)

################################################################################################################
############ DBH Formatting ####################################################################################
################################################################################################################

if ("dbh" %in% names(data)) {
  data <- data %>%
    dplyr::rename(DBH = dbh)
}

# Set a minimum DBH of 1
if ("DBH" %in% names(data)) {
  data <- data %>%
    dplyr::mutate(DBH = as.numeric(DBH))
  
  clamped <- sum(data$DBH < 1, na.rm = TRUE)
  
  data <- data %>%
    dplyr::mutate(DBH = ifelse(!is.na(DBH) & DBH < 1, 1, DBH))
  
  if (clamped > 0) cat(sprintf("Clamped %d row(s) with DBH < 1 to 1\n", clamped))
}

# Convert DBH from inches to centimeters if necessary
if (isFALSE(DBH_CM)) {
  data <- data %>%
    dplyr::mutate(DBH = DBH * 2.54)
  
  cat("Converted DBH from inches to centimeters (×2.54)\n")
  
} else {
  cat("DBH already in centimeters; no conversion necessary.\n")
}

################################################################################################################
############ Standardize Uploaded Data ########################################################################
################################################################################################################

if ("BeetlesPresent" %in% names(data)) {
  data <- data %>%
    dplyr::mutate(
      BeetlesPresent = tolower(trimws(BeetlesPresent)),
      BeetlesPresent = ifelse(is.na(BeetlesPresent), "no", BeetlesPresent)
    )
}

if ("BeetlesPresentFirstYear" %in% names(data)) {
  data <- data %>%
    dplyr::mutate(
      BeetlesPresentFirstYear = tolower(trimws(BeetlesPresentFirstYear)),
      BeetlesPresentFirstYear = ifelse(is.na(BeetlesPresentFirstYear), "no", BeetlesPresentFirstYear)
    )
}

if (!any(c("BeetlesPresent", "BeetlesPresentFirstYear") %in% names(data))) {
  stop("Neither 'BeetlesPresent' nor 'BeetlesPresentFirstYear' found in dataset.")
}

# Remove trees with missing coordinates or DBH
data <- data %>%
  dplyr::filter(!is.na(x) & !is.na(y) & !is.na(DBH))

# Convert tree coordinates from meters to kilometers
data <- data %>%
  dplyr::mutate(
    x = x / 1000,
    y = y / 1000
  )

################################################################################################################
############ Generalized Data Preprocessing ####################################################################
################################################################################################################

# Convert infestation state into logical tree-level data and initialize infestation timing
preprocess_data <- function(data) {
  required_columns <- c("x", "y", "BeetlesPresent", "DBH")
  missing_columns <- setdiff(required_columns, names(data))
  if (length(missing_columns) > 0) {
    stop(sprintf("Error: Missing required column(s): %s",
                 paste(missing_columns, collapse = ", ")))
  }
  
  # Initialize infestation state and infestation year using BeetlesPresent
  data <- data %>%
    dplyr::mutate(
      Infested      = ifelse(BeetlesPresent == "yes", TRUE, FALSE),
      Infested_Tick = ifelse(BeetlesPresent == "yes", 0, NA_integer_)
    )
  
  data <- data %>%
    dplyr::select(x, y, BeetlesPresent, DBH, Infested, Infested_Tick, dplyr::everything())
  
  return(data)
}

data <- preprocess_data(data)

################################################################################################################
############ Prepare GIS Background for Simulation Snapshots ###################################################
################################################################################################################

GIS_BACKGROUND_FILE <- NULL
GIS_INITIAL_BOUNDS  <- NULL
GIS_FRAME_KEEP_IDX  <- NULL
GIS_CREDIT          <- NULL

if (isTRUE(CONFIG$RUN_SIMULATION) && isTRUE(CONFIG$SNAPSHOT) && isTRUE(CONFIG$GIS_BACKGROUND)) {
  gis_prepared <- tryCatch({
    if (!requireNamespace("sf", quietly = TRUE) ||
        !requireNamespace("terra", quietly = TRUE) ||
        !requireNamespace("maptiles", quietly = TRUE)) {
      stop("GIS backgrounds require the 'sf', 'terra', and 'maptiles' packages.")
    }
    
    # Frame trees using dataset coordinates
    gis_idx <- which(is.finite(data$x) & is.finite(data$y))
    if (length(gis_idx) == 0L) stop("No valid tree coordinates to define GIS extent.")
    
    # Simulation coordinates are in km; EPSG:3857 imagery uses meters.
    sx <- data$x[gis_idx] * 1000
    sy <- data$y[gis_idx] * 1000
    buffer_m <- as.numeric(CONFIG$GIS_BUFFER_KM) * 1000
    if (!is.finite(buffer_m) || buffer_m <= 0) stop("GIS_BUFFER_KM must be positive.")
    
    # Optionally exclude the most distant trees from GIS framing.
    trim_pct <- as.numeric(CONFIG$GIS_STATIC_OUTLIER_PERCENT)
    if (length(trim_pct) != 1L || !is.finite(trim_pct) ||
        trim_pct < 0 || trim_pct >= 100) {
      stop("GIS_STATIC_OUTLIER_PERCENT must be >= 0 and < 100.")
    }
    
    n_trim <- floor(length(sx) * trim_pct / 100)
    static_idx <- seq_along(sx)
    
    if (n_trim > 0L) {
      # Use the median center to reduce sensitivity to distant outliers.
      dist_sq <- (sx - median(sx))^2 + (sy - median(sy))^2
      static_idx <- order(dist_sq)[seq_len(length(sx) - n_trim)]
      message("GIS framing excludes ", n_trim, " distant trees.")
    }
    
    # Preserve original data row indices for snapshot framing in ALB_ABM.R
    frame_keep_idx <- gis_idx[static_idx]
    static_x <- sx[static_idx]
    static_y <- sy[static_idx]
    
    static_bounds <- c(
      xmin = min(static_x) - buffer_m, xmax = max(static_x) + buffer_m,
      ymin = min(static_y) - buffer_m, ymax = max(static_y) + buffer_m
    )
    
    # Cover the selected framing mode (margins and framing)
    if (CONFIG$ZOOM_MODE == "static") {
      x_range <- range(static_x)
      y_range <- range(static_y)
      pad <- buffer_m
    } else {
      x_range <- range(static_x)
      y_range <- range(static_y)
      pad <- max(buffer_m, diff(x_range) * 0.05,
                 diff(y_range) * 0.05, 500)
    }
    
    center_x <- mean(x_range)
    center_y <- mean(y_range)
    half_span <- max(diff(x_range), diff(y_range), 1000) / 2 + pad
    half_span <- half_span * 1.05
    request_bounds <- c(
      xmin = center_x - half_span, xmax = center_x + half_span,
      ymin = center_y - half_span, ymax = center_y + half_span
    )
    
    # Reduce resolution if creating excessive map tiles
    gis_zoom <- as.integer(CONFIG$GIS_ZOOM)
    if (length(gis_zoom) != 1L || is.na(gis_zoom) || gis_zoom < 0L) {
      stop("GIS_ZOOM must be a nonnegative integer.")
    }
    tile_count <- function(z) {
      tile_width <- 2 * pi * 6378137 / (2^z)
      nx <- ceiling(request_bounds[["xmax"]] / tile_width) -
        floor(request_bounds[["xmin"]] / tile_width)
      ny <- ceiling(request_bounds[["ymax"]] / tile_width) -
        floor(request_bounds[["ymin"]] / tile_width)
      nx * ny
    }
    while (gis_zoom > 0L && tile_count(gis_zoom) > 128L) {
      gis_zoom <- gis_zoom - 1L
    }
    if (gis_zoom < as.integer(CONFIG$GIS_ZOOM)) {
      message("GIS zoom reduced to ", gis_zoom, " to limit tile downloads.")
    }
    
    gis_dir <- file.path(proj_root, "GIS")
    dir.create(gis_dir, recursive = TRUE, showWarnings = FALSE)
    raster_file <- file.path(
      gis_dir,
      paste0(STATECALL, "_", gsub("[^A-Za-z0-9]", "_", CONFIG$GIS_PROVIDER),
             "_z", gis_zoom, "_3857.tif")
    )
    
    needs_download <- !file.exists(raster_file)
    if (!needs_download) {
      ext <- terra::ext(terra::rast(raster_file))
      needs_download <- ext$xmin > request_bounds["xmin"] ||
        ext$xmax < request_bounds["xmax"] ||
        ext$ymin > request_bounds["ymin"] ||
        ext$ymax < request_bounds["ymax"]
    }
    
    if (needs_download) {
      bbox <- sf::st_bbox(
        stats::setNames(as.numeric(request_bounds[c("xmin", "ymin", "xmax", "ymax")]),
                        c("xmin", "ymin", "xmax", "ymax")),
        crs = sf::st_crs(3857)
      )
      tiles <- maptiles::get_tiles(
        x = sf::st_as_sfc(bbox), provider = CONFIG$GIS_PROVIDER,
        zoom = gis_zoom, crop = FALSE, project = FALSE,
        cachedir = file.path(gis_dir, "tile_cache"), verbose = TRUE
      )
      terra::writeRaster(tiles, raster_file, overwrite = TRUE)
    }
    
    list(file = raster_file, bounds = static_bounds, keep_idx = frame_keep_idx,
         credit = maptiles::get_credit(CONFIG$GIS_PROVIDER))
  }, error = function(e) {
    warning("GIS background disabled for this run: ", conditionMessage(e))
    NULL
  })
  
  if (!is.null(gis_prepared)) {
    GIS_BACKGROUND_FILE <- gis_prepared$file
    GIS_INITIAL_BOUNDS  <- gis_prepared$bounds
    GIS_FRAME_KEEP_IDX  <- gis_prepared$keep_idx
    GIS_CREDIT          <- gis_prepared$credit
    message("GIS background ready: ", GIS_BACKGROUND_FILE)
  }
  rm(gis_prepared)
}
