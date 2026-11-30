
################################################################################################################
############ Define Utility Functions ##########################################################################
################################################################################################################

# 1. Generate unique tree IDs
make_tree_ids <- function(n) {
  number_part   <- sprintf("%04d", seq_len(min(n, 10000)))
  letters_grid  <- expand.grid(LETTERS, LETTERS, LETTERS)
  letter_part   <- apply(letters_grid, 1, paste, collapse = "")
  paste0(
    rep(number_part, each = length(letter_part), length.out = n),
    rep(letter_part, times = length(number_part), length.out = n)
  )
}

# 2. Convert logical values
to_bool <- function(x, na_as = FALSE) {
  if (is.logical(x)) y <- x
  else if (is.numeric(x)) y <- x != 0
  else if (is.character(x)) y <- toupper(trimws(x)) %in% c("TRUE","T","1","YES","Y")
  else y <- as.logical(x)
  y[is.na(y)] <- na_as
  y
}

################################################################################################################
############ Define Virtual Radius Neighbor Finder #############################################################
################################################################################################################

# 1. Construct spatial grid and radius query function
make_radius_query_grid <- function(coords, radius, cell_size = radius) {
  stopifnot(is.matrix(coords), ncol(coords) == 2)
  if (!is.finite(radius) || radius <= 0) stop("radius must be > 0")
  
  N <- nrow(coords)
  x <- coords[,1]
  y <- coords[,2]
  
  # 2. Assign trees to grid cells
  xmin <- min(x); ymin <- min(y)
  gx <- as.integer(floor((x - xmin) / cell_size))
  gy <- as.integer(floor((y - ymin) / cell_size))
  
  gy_min <- min(gy)
  n_gy   <- max(gy) - gy_min + 1L
  cell_key <- gx * n_gy + (gy - gy_min)
  
  # 3. Index grid cells and construct lookup
  ord <- order(cell_key)
  key_sorted <- cell_key[ord]
  is_new_run <- c(TRUE, key_sorted[-1L] != key_sorted[-length(key_sorted)])
  run_starts <- which(is_new_run)
  indptr <- c(run_starts, length(ord) + 1L)
  unique_keys <- key_sorted[is_new_run]
  
  key_to_pos <- new.env(parent = emptyenv())
  for (i in seq_along(unique_keys))
    assign(as.character(unique_keys[i]), i, envir = key_to_pos)
  
  neighbor_offsets <- -1L:1L
  radius_sq <- radius * radius
  
  # 4. Retrieve tree indices from a grid cell
  get_cell_slice <- function(k) {
    p <- get0(as.character(k), envir = key_to_pos, inherits = FALSE)
    if (is.null(p)) return(integer(0))
    ord[indptr[p]:(indptr[p + 1L] - 1L)]
  }
  
  # 5. Find neighbors within the specified radius
  getter <- function(i) {
    base_key <- gx[i] * n_gy + (gy[i] - gy_min)
    cand <- integer(0)
    
    for (dx in neighbor_offsets)
      for (dy in neighbor_offsets)
        cand <- c(cand, get_cell_slice(base_key + dx * n_gy + dy))
    
    cand <- cand[cand != i]
    if (!length(cand)) return(integer(0))
    
    dx <- x[cand] - x[i]
    dy <- y[cand] - y[i]
    keep <- cand[(dx*dx + dy*dy) <= radius_sq]
    
    storage.mode(keep) <- "integer"
    keep
  }
  
  # 6. Return virtual proximity object
  obj <- list(getter = getter, N = N)
  class(obj) <- "longnb"
  obj
}

# Define indexing methods for virtual proximity objects
`[[.longnb` <- function(x, i) x$getter(i)
`[.longnb`  <- function(x, i) lapply(i, x$getter)
length.longnb <- function(x) x$N
names.longnb  <- function(x) NULL

################################################################################################################
############ Prepare Tree IDs and Initial Infestation State ####################################################
################################################################################################################

# 1. Generate and validate tree IDs
if (!"TreeID" %in% names(data)) {
  data$TreeID <- make_tree_ids(nrow(data))
}
data$TreeID <- as.character(data$TreeID)
if (anyDuplicated(data$TreeID)) stop("TreeIDs must be unique.")

# 2. Record initial infestation and tree counts
if ("Infested" %in% names(data)) {
  pre_inf <- sum(to_bool(data$Infested))
  pre_total <- nrow(data)
}

################################################################################################################
############ Build Virtual Proximity Matrices ###################################################################
################################################################################################################

cat(sprintf(
  "Building virtual proximity matrices for %d trees (long = %.4f km, short = %.4f km, survey = %.4f km)...\n",
  nrow(data), RADIUS1, RADIUS2, SURVEYRADIUS
))

prox_build_start <- Sys.time()

# 1. Build large-distance proximity index
proximity_idx <- make_radius_query_grid(
  as.matrix(data[,c("x","y")]), RADIUS1
)

# 2. Build small-distance proximity index
short_idx <- make_radius_query_grid(
  as.matrix(data[,c("x","y")]), RADIUS2
)

# 3. Build survey-detection proximity index
detect_idx <- make_radius_query_grid(
  as.matrix(data[,c("x","y")]), SURVEYRADIUS
)


################################################################################################################
############ Validate Proximity Matrix Construction ############################################################
################################################################################################################

# 1. Verify infestation and tree counts remain unchanged
if (exists("pre_inf")) {
  post_inf <- sum(to_bool(data$Infested))
  if (post_inf != pre_inf || nrow(data) != pre_total)
    stop("Seed invariants changed after proximity build.")
}

# 2. Report construction time
cat(sprintf(
  "Virtual proximity matrices ready (%.2f seconds).\n",
  as.numeric(difftime(Sys.time(), prox_build_start, units = "secs"))
))
