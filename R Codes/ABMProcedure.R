################################################################################################################
############ Overview ##########################################################################################
################################################################################################################
#
# From this script you may configures and execute the entire model.
# The "Configuration" section includes all toggles and inputs needed to run the model.
# The "Call Model Procedures" and "Run Simulation" section will call all other codes needed to run the model. 
#
################################################################################################################
############ Set Directory ###################################################################################
################################################################################################################

if (Sys.getenv("PROJECT_HOME") != "") {
  proj_root <- Sys.getenv("PROJECT_HOME")
  msg <- "Using PROJECT_HOME from environment variable"
} else if (requireNamespace("here", quietly = TRUE)) {
  proj_root <- here::here()
  msg <- "Using here::here() to detect project root"
} else {
  proj_root <- getwd()
  msg <- "Using current working directory (getwd()) as project root"
}

func_dir <- file.path(proj_root, "Functions")

cat(msg, "\n")
cat("Project root is:     ", proj_root, "\n")
cat("Functions folder is: ", func_dir, "\n")

if (!dir.exists(func_dir)) {
  stop("Functions folder does not exist: ", func_dir)
}

cat("Contents of Functions folder:\n")
print(list.files(func_dir))

################################################################################################################
############ Configuration ###################################################################################
################################################################################################################

CONFIG <- list(
  
  # Optional label appended to all output filenames
  PREFIX = "",
  
  # Set the seed for reproducibility
  USE_FIXED_SEED = FALSE,
  RNG_SEED = 145,
  
  # Select a state dataset.
  STATECALL = "OH",
  
  #Specify if the DBH input units are in centimeters or inches. 
  DBH_CM = FALSE, # Converts DBH from inches to centimeters if FALSE
  
  # Expected ALB generation time (years)
  GENERATION_TIME = 2, # Time between becoming infested and acting as a source for spreading infestation
  
  # Snapshot controls
  SNAPSHOT = FALSE, # Plot the trees and infestation states for each year
  # Determines which trees plotted and draw order.
  DISPLAY_TREE_COLORS = c("green","red", "purple"), # "green" = uninfested, "red" = undetected infested, "purple" = detected infested
  ZOOM_MODE = "static", # "static" = fixed viewing frame, "dynamic" = frame changes to fix current trees each tick
  SNAPSHOT_BASE_SIZE = 0.35, # Size of dots representing trees in plots
  SNAPSHOT_NEW_INFEST_SIZE = 1.2, # Size of newly infested tree dots each year
  GIS_BACKGROUND = TRUE, # Places snapshots over GIS background
  GIS_PROVIDER = "Esri.WorldGrayCanvas", # GIS database provider
  GIS_ZOOM = 12, # GIS image resolution
  GIS_BUFFER_KM = 15, # Adds additional space to GIS image bounds to ensure coverage
  GIS_STATIC_OUTLIER_PERCENT = 0.5, # Reframes snapshot to ignore specified percent of outliers
  
  # Recalculate References
  RECALCULATE_SP_LOOKUP        = TRUE, # Recalculate the source pressure probability (p_SP)
  RECALCULATE_DBH_LOOKUP       = TRUE, # Recalculate the DBH infestation probability (p_DBH)
  RECALCULATE_NEAREST_NEIGHBOR = TRUE, # Recalculate the nearest-infested-neighbor probability (p_NN)
  
  # Use precomputed probability analyses from a different state
  USE_DIFFERENT_STATE_SELECTION = FALSE, # Loads in precomputed analyses
  
  STATECALL_DBH_LOOKUP        = "MA", # State prefix on requested precomputed analyses
  STATECALL_SP_LOOKUP         = "MA", # State prefix on requested precomputed analyses
  STATECALL_NEAREST_NEIGHBOR  = "MA", # State prefix on requested precomputed analyses
  
  # Proximity matrix recalculation: expressed in KM
  RADIUS1      = 0.6096, # Large proximity radius; Used to calculate SPScore and nearest-infested distance
  RADIUS2      = 0.3048, # Small proximity radius; Used to calculate SPScore and construct the Risk List
  SURVEYRADIUS = 0.650, # Radius defining survey group area for each survey event
  
  # First-year infestation flag to initialize infested trees
  USE_FIRST_YEAR_FLAG = TRUE, # TRUE = use BeetlesPresentFirstYear; FALSE = use BeetlesPresent 
  
  # Parallel execution
  RUN_SIMULATION = TRUE, # Run any simulations
  RUN_PARALLEL = TRUE, # Run simulations using parallel processing
  LOOP_COUNT   = 1, # Runs the specified number of simulations, if RUN_PARALLEL = TRUE
  
  # Detection settings
  DETECTION_COUNT       = c(130), # Survey events per tick in non-parallel simulations
  DETECTION_COUNTS_LIST = c(136), # Survey events per tick for each parallel simulation
  DETECTION_RATE        = 0.7,    # Probability of detecting each undetected infested tree during a survey

  # Removal settings
  REMOVAL_COUNT       = c(100), # Removal events per tick in non-parallel simulations
  REMOVAL_COUNTS_LIST = c(100), # Removal events per tick for each parallel simulation
  REMOVAL_PREFERENCE  = "infestation density", # # Prioritize survey groups by: "infestation density", "cost", or "random"
  
  # Simulation length
  MAX_TICKS = 40, # Determines how many years should the simulation run for
  
  # Model outputs
  SAVE_SUMMARY_CSV       = TRUE,   # Save the combined simulation summaries as a CSV file
  SAVE_TREE_HANDLING_RDS = FALSE,  # Save tree handling records as an RDS file (parallel simulations only)

  LOG_INFESTED_RECORDS   = FALSE,  # Record newly infested trees and their infestation probability components
  SAVE_INFESTED_CSV      = FALSE,  # Save infestation records as a CSV file; requires LOG_INFESTED_RECORDS = TRUE
  SAVE_INFESTED_TREE_LOCATIONS_RDS = TRUE, # Save TreeID, coordinates, and infestation year; requires LOG_INFESTED_RECORDS = TRUE

  SAVE_EXCEL_WORKBOOK    = FALSE,  # Save simulation outputs and configuration information in an Excel workbook
  SAVE_PLOTS_PDF         = TRUE    # Generate and save a PDF containing plots of major simulation outputs
  
)

# Unpack Config
list2env(CONFIG, envir = .GlobalEnv)

################################################################################################################
############ Call Model Procedures ##############################################################################
################################################################################################################

source(file.path(func_dir, "Initialize.R"))
source(file.path(func_dir, "Preprocessing.R"))
source(file.path(func_dir, "NearestNeighborCalculation.R"))
source(file.path(func_dir, "LambdaCalculator.R"))
source(file.path(func_dir, "SPLookUpCalculator.R"))
source(file.path(func_dir, "DBHLookUpCalculator.R"))
source(file.path(func_dir, "ProxMatrix.R"))

################################################################################################################
############ Run Simulation ####################################################################################
################################################################################################################

if (isTRUE(CONFIG$RUN_SIMULATION)) {
  cat("RUN_SIMULATION = TRUE — sourcing ALB_ABM.R and starting simulation...\n")
  source(file.path(func_dir, "ALB_ABM.R"))
} else {
  cat("RUN_SIMULATION = FALSE — simulation skipped. ALB_ABM.R not sourced.\n")
}
