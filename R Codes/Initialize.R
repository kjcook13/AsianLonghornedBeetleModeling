#############################################################################################################
############ Set Project, Data, & Output Directories ########################################################
#############################################################################################################

project_root <- proj_root
data_dir     <- file.path(project_root, "Data")
output_dir   <- file.path(project_root, "Outputs")
output_folder   <- file.path(project_root, "Outputs")

if (!dir.exists(data_dir)) {
  stop("Data directory not found: ", data_dir)
}

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
  message("Created output directory: ", output_dir)
}

dataset_path <- file.path(
  data_dir,
  paste0(STATECALL, "_FullRunDataset.csv")
)

message("Project root:       ", project_root)
message("Data directory:     ", data_dir)
message("Output directory:   ", output_dir)
message("Dataset path:       ", dataset_path, "\n")


################################################################################################################
############ Output File Labeling #############################################################################
################################################################################################################

add_prefix <- function(filename, prefix = CONFIG$PREFIX) {
  p <- tryCatch(as.character(prefix)[1], error = function(e) "")
  if (is.na(p) || !nzchar(p)) return(filename)
  paste0(p, "_", filename)
}

#############################################################################################################
############ Set Fixed Randomization Seed if Enabled ########################################################
#############################################################################################################

if (isTRUE(USE_FIXED_SEED)) {
  set.seed(RNG_SEED)
  cat(sprintf("Fixed RNG seed set to %d\n", RNG_SEED))
} else {
  cat("RNG seed is not fixed; using default random state\n")
}

#############################################################################################################
############ Install and Load Required Packages #############################################################
#############################################################################################################

load_pkgs <- function(pkgs) {
  installed <- rownames(installed.packages())
  missing   <- setdiff(pkgs, installed)
  
  if (length(missing)) {
    install.packages(
      missing,
      dependencies = TRUE,
      repos = "https://cran.r-project.org"
    )
  }
  
  invisible(lapply(pkgs, library, character.only = TRUE))
}


REQUIRED_PKGS <- c(
  "readr", "dplyr", "ggplot2", "reshape2", "tidyverse",
  "doParallel", "foreach", "data.table", "openxlsx", "RColorBrewer",
  "tidyr", "MASS", "fitdistrplus", "spatstat", "spatstat.geom",
  "sp", "raster", "janitor", "minpack.lm",
  "sf", "terra", "maptiles"
)

load_pkgs(REQUIRED_PKGS)

start_time <- Sys.time()
