base_path <- '/Users/ethandoherty/Library/CloudStorage/Box-Box/Ethan PostDoc Research/Final Model Codes/v4.6OutputComparisons/v4.6MA'
template_file <- file.path(base_path, "ABMProcedure.R")
params_file   <- file.path(base_path, "detect_params.csv")

# Read template + parameter table
lines  <- readLines(template_file)
params <- read.csv(params_file, stringsAsFactors = FALSE)

# Safety check (optional but nice)
stopifnot(all(c("Run", "detect_count", "detect_radius") %in% names(params)))

for (i in seq_len(nrow(params))) {
  
  prefix <- params$Run[i]                 # e.g., 1..100
  det_ct <- params$detect_count[i]        # integer
  rad    <- params$detect_radius[i]       # double
  
  new_lines <- lines
  
  # Replace PREFIX line
  new_lines <- gsub(
    'PREFIX\\s*=\\s*".*?"',
    sprintf('PREFIX = "Run%s"', prefix),
    new_lines
  )
  
  # Replace DETECTION_COUNTS_LIST line
  new_lines <- gsub(
    'DETECTION_COUNTS_LIST\\s*=\\s*c\\([^\\)]*\\)',
    sprintf('DETECTION_COUNTS_LIST = c(%d)', det_ct),
    new_lines
  )
  
  # Replace SURVEYRADIUS line (supports decimals)
  new_lines <- gsub(
    'SURVEYRADIUS\\s*=\\s*[0-9.]+',
    sprintf('SURVEYRADIUS = %.2f', rad),
    new_lines
  )
  
  # Write out new file
  out_file <- file.path(base_path, sprintf("ABMProcedure_%03d.R", as.integer(prefix)))
  writeLines(new_lines, out_file)
}
