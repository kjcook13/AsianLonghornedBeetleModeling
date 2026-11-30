
# Determine whether to load an existing nearest-neighbor analysis or calculate a new one
RECALCULATE_NEAREST_NEIGHBOR  <- isTRUE(get0("RECALCULATE_NEAREST_NEIGHBOR",  ifnotfound = FALSE))
USE_DIFFERENT_STATE_SELECTION <- isTRUE(get0("USE_DIFFERENT_STATE_SELECTION", ifnotfound = FALSE))
STATECALL_NEAREST_NEIGHBOR    <- get0("STATECALL_NEAREST_NEIGHBOR", ifnotfound = STATECALL)
LOAD_STATE <- if (USE_DIFFERENT_STATE_SELECTION && !RECALCULATE_NEAREST_NEIGHBOR) STATECALL_NEAREST_NEIGHBOR else STATECALL

# Paths, and loading precomputed analyses
G_eval_output_path_load <- file.path(output_folder, sprintf("%s_G_eval_outputs.rds", LOAD_STATE))
G_eval_output_path_save <- file.path(output_folder, sprintf("%s_G_eval_outputs.rds", STATECALL))

cat(sprintf("Nearest-neighbor analysis (p_NN): LOAD_STATE=%s | RUN_STATE=%s | RECALCULATE=%s\n",
            LOAD_STATE, STATECALL, as.character(RECALCULATE_NEAREST_NEIGHBOR)))

SHOULD_RECALC <- TRUE
if (!RECALCULATE_NEAREST_NEIGHBOR && file.exists(G_eval_output_path_load)) {
  cat("Loading precomputed nearest-neighbor G-function values from:", G_eval_output_path_load, "...\n")
  G_eval_outputs <- readRDS(G_eval_output_path_load)
  
  needed <- c("r", "G_infinf", "G_uninf_inf", "P_infestation")
  
  if (all(needed %in% names(G_eval_outputs))) {
    r                        <- G_eval_outputs$r
    G_infinf_values          <- G_eval_outputs$G_infinf
    G_cross_uninf_inf_values <- G_eval_outputs$G_uninf_inf
    P_values_ratio           <- G_eval_outputs$P_infestation
    
    # Restore continuous approximations of the G-functions from previously evaluated values
    G_inf_inf         <<- approxfun(r, G_infinf_values, rule = 2)
    G_cross_uninf_inf <<- approxfun(r, G_cross_uninf_inf_values, rule = 2)
    
    SHOULD_RECALC <- FALSE
    cat("Using precomputed nearest-neighbor G-functions. Skipping recalculation.\n")
  } else {
    cat("Precomputed nearest-neighbor analysis is missing required values; recalculating...\n")
  }
}

if (SHOULD_RECALC) {
  cat("Calculating nearest-neighbor G-functions and infestation probability (p_NN)...\n")
  
  ################################################################################################################
  ############ Construct Spatial Point Pattern #################################################################
  ################################################################################################################
  
  # 1. Convert infestation status into infested ("yes") and uninfested ("no") trees
  cat("Using", nrow(data), "trees in the spatial point pattern; infestation states:\n")
  print(table(data$BeetlesPresent))
  
  data$BeetlesPresent <- factor(data$BeetlesPresent, levels = c("yes", "no"))
  
  # 2. Create spatial point pattern
  pp <- ppp(
    x = data$x,
    y = data$y,
    marks = data$BeetlesPresent,
    window = owin(
      xrange = range(data$x, na.rm = TRUE),
      yrange = range(data$y, na.rm = TRUE)
    )
  )
  
  cat("Spatial point pattern created with infestation states:\n")
  print(levels(marks(pp)))
  
  # 3. Set the largest nearest-neighbor distance (rmax) to RADIUS2
  rmax <- RADIUS2
  
  ################################################################################################################
  ############ Nearest-Neighbor G-Function for Infested Trees ####################################################
  ################################################################################################################
  
  # 1. Calculate the nearest-neighbor G-function for infested trees (G_I)
  G_infested <- Gest(subset(pp, marks(pp) == "yes"), rmax = rmax)
  
  plot(
    G_infested,
    main = "G-function for Infested Trees",
    xlab = "Distance (r)",
    ylab = "G(r)",
    col = "darkgreen"
  )
  
  # 2. Extract G-function estimates
  G_data <- data.frame(
    r = G_infested$r,
    G = G_infested$km
  )
  
  # 3. Select valid observations for fitting
  gd <- subset(
    G_data,
    is.finite(r) & is.finite(G) & r > 0 & G > 0 & G < 0.999
  )
  
  # 4. Fit exponential function or use continuous interpolation if data is too little
  if (nrow(gd) < 5) {
    warning("Insufficient mid-range points; using nonparametric G_inf_inf.")
    
    G_inf_inf <- approxfun(
      G_data$r,
      pmin(pmax(G_data$G, 1e-6), 0.999),
      rule = 2
    )
    
    a_fit <- NA_real_
    b_fit <- NA_real_
    
    G_data$G_fitted <- G_inf_inf(G_data$r)
    
  } else {
    
    # Scale distances for numerical stability
    r_scale <- as.numeric(quantile(gd$r, 0.90, na.rm = TRUE))
    
    if (!is.finite(r_scale) || r_scale <= 0) {
      r_scale <- max(gd$r, na.rm = TRUE)
    }
    
    gd$r_scaled <- gd$r / r_scale
    
    # Calculate robust starting parameters
    a0 <- min(max(gd$G, na.rm = TRUE), 0.999)
    eps <- 1e-8
    
    gfrac <- pmin(pmax(gd$G / a0, eps), 1 - eps)
    z <- -log1p(-gfrac)
    
    ok <- is.finite(z) & is.finite(gd$r_scaled) & gd$r_scaled > 0
    
    if (sum(ok) >= 2) {
      b0 <- suppressWarnings(
        coef(lm(z[ok] ~ 0 + gd$r_scaled[ok]))[[1]]
      )
      
      if (!is.finite(b0) || b0 <= 0) {
        b0 <- 1
      }
    } else {
      b0 <- 1
    }
    
    # Fit G_I(r) = a * (1 - exp(-b * r)), with 0 <= a <= 0.999 and b >= 0
    fit <- minpack.lm::nlsLM(
      G ~ a * (1 - exp(-b * r_scaled)),
      data = gd,
      start = list(a = a0, b = b0),
      lower = c(0, 0),
      upper = c(0.999, Inf)
    )
    
    ce <- coef(fit)
    
    a_fit <- unname(ce["a"])
    b_fit <- unname(ce["b"]) / r_scale
    
    # Define fitted function
    G_inf_inf <- function(r) {
      a_fit * (1 - exp(-b_fit * r))
    }
    
    G_data$G_fitted <- G_inf_inf(G_data$r)
    
    cat(
      "Fitted infested-to-infested G-function parameters: ",
      sprintf("a=%.4f, b=%.4f (per unit r)\n", a_fit, b_fit)
    )
  }
  
  # 5. Plot observed and fitted G-functions
  plot(
    G_data$r,
    G_data$G,
    main = "G-function with Best Fit Curve",
    xlab = "Distance (r)",
    ylab = "G(r)",
    col = "darkgreen",
    pch = 20
  )
  
  lines(G_data$r, G_data$G_fitted, col = "blue", lwd = 2)
  
  # 6. Report fitted function
  if (is.finite(a_fit) && is.finite(b_fit)) {
    cat("Fitted infested-to-infested G-function:\n")
    cat(
      "   G(r) =", round(a_fit, 3),
      "* (1 - exp(-", round(b_fit, 3), " * r))\n"
    )
  } else {
    cat("Using nonparametric infested-to-infested G-function approximation (approxfun).\n")
  }
  
  ################################################################################################################
  ############ Cross-Type Nearest-Neighbor G-Function ###########################################################
  ################################################################################################################
  
  # 1. Calculate the cross-type nearest-neighbor G-function from infested to uninfested trees
  G_cross_infested_to_uninfested <- Gcross(
    pp,
    i = "yes",
    j = "no",
    rmax = rmax
  )
  
  # 2. Plot cross-G function
  plot(
    G_cross_infested_to_uninfested,
    main = "G-cross: Infested to Uninfested Trees",
    xlab = "Distance (r)",
    ylab = "G_cross(r)",
    col = "darkblue"
  )
  
  lines(
    G_cross_infested_to_uninfested$r,
    G_cross_infested_to_uninfested$theo,
    col = "red",
    lty = 2
  )
  
  legend(
    "bottomright",
    legend = c("Observed", "Theoretical (CSR)"),
    col = c("darkblue", "red"),
    lty = c(1, 2)
  )
  
  # 3. Extract G-function estimates
  G_cross_data <- data.frame(
    r = G_cross_infested_to_uninfested$r,
    G_cross = G_cross_infested_to_uninfested$km
  )
  
  # 4. Select valid observations for fitting
  gdc <- subset(
    G_cross_data,
    is.finite(r) & is.finite(G_cross) &
      r > 0 & G_cross > 0 & G_cross < 0.999
  )
  
  # 5. Fit exponential function or use continuous interpolation
  if (nrow(gdc) < 5) {
    warning("Insufficient mid-range points; using nonparametric G_cross_uninf_inf.")
    
    G_cross_uninf_inf <- approxfun(
      G_cross_data$r,
      pmin(pmax(G_cross_data$G_cross, 1e-6), 0.999),
      rule = 2
    )
    
    a_cross_fit <- NA_real_
    b_cross_fit <- NA_real_
    
    G_cross_data$G_cross_fitted <- G_cross_uninf_inf(G_cross_data$r)
    
  } else {
    
    dfc <- data.frame(
      r = gdc$r,
      G = gdc$G_cross
    )
    
    # Scale distances for numerical stability
    r_scale <- as.numeric(quantile(dfc$r, 0.90, na.rm = TRUE))
    
    if (!is.finite(r_scale) || r_scale <= 0) {
      r_scale <- max(dfc$r, na.rm = TRUE)
    }
    
    dfc$r_scaled <- dfc$r / r_scale
    
    # Calculate robust starting parameters
    a0 <- min(max(dfc$G, na.rm = TRUE), 0.999)
    eps <- 1e-8
    
    gfrac <- pmin(pmax(dfc$G / a0, eps), 1 - eps)
    z <- -log1p(-gfrac)
    
    ok <- is.finite(z) & is.finite(dfc$r_scaled) & dfc$r_scaled > 0
    
    if (sum(ok) >= 2) {
      b0 <- suppressWarnings(
        coef(lm(z[ok] ~ 0 + dfc$r_scaled[ok]))[[1]]
      )
      
      if (!is.finite(b0) || b0 <= 0) {
        b0 <- 1
      }
    } else {
      b0 <- 1
    }
    
    # Fit the cross-G function G(r) = a_c * (1 - exp(-b_c * r))
    fitc <- minpack.lm::nlsLM(
      G ~ a * (1 - exp(-b * r_scaled)),
      data = dfc,
      start = list(a = a0, b = b0),
      lower = c(0, 0),
      upper = c(0.999, Inf)
    )
    
    cec <- coef(fitc)
    
    a_cross_fit <- unname(cec["a"])
    b_cross_fit <- unname(cec["b"]) / r_scale
    
    # Define fitted cross-G function
    G_cross_uninf_inf <- function(r) {
      a_cross_fit * (1 - exp(-b_cross_fit * r))
    }
    
    G_cross_data$G_cross_fitted <- G_cross_uninf_inf(G_cross_data$r)
    
    cat(
      "Fitted cross-type G-function (infested to uninfested) parameters: ",
      sprintf("a=%.4f, b=%.4f (per unit r)\n", a_cross_fit, b_cross_fit)
    )
  }
  
  # 6. Plot observed and fitted cross-G functions
  plot(
    G_cross_data$r,
    G_cross_data$G_cross,
    main = "G-cross with Best Fit Curve",
    xlab = "Distance (r)",
    ylab = "G_cross(r)",
    col = "darkblue",
    pch = 20
  )
  
  lines(
    G_cross_data$r,
    G_cross_data$G_cross_fitted,
    col = "green",
    lwd = 2
  )
  
  # 7. Report fitted cross-G function
  if (is.finite(a_cross_fit) && is.finite(b_cross_fit)) {
    cat("Fitted cross-type G-function (infested to uninfested):\n")
    cat(
      "   G_cross(r) =", round(a_cross_fit, 3),
      "* (1 - exp(-", round(b_cross_fit, 3), " * r))\n"
    )
  } else {
    cat("Using nonparametric cross-type G-function approximation (approxfun).\n")
  }
  
  ################################################################################################################
  ############ Calculate Nearest-Infested-Neighbor Probability (p_NN) ##########################################
  ################################################################################################################
  
  # 1. Define distance values
  r <- seq(0, rmax, length.out = 500)
  
  # 2. Evaluate the fitted G-functions at each distance
  G_infinf_values <- sapply(r, G_inf_inf)
  G_cross_uninf_inf_values <- sapply(r, G_cross_uninf_inf)
  
  # 3. Calculate p_NN(r) = G_I(r) / (G_I(r) + G_U(r))
  P_infestation_ratio <- function(r) {
    G_infinf <- G_inf_inf(r)
    G_uninf_inf <- G_cross_uninf_inf(r)
    
    return(G_infinf / (G_infinf + G_uninf_inf))
  }
  
  # 4. Evaluate p_NN at each distance
  P_values_ratio <- sapply(r, P_infestation_ratio)
  
  ################################################################################################################
  ############ Plot Nearest-Neighbor Analysis ####################################################################
  ################################################################################################################
  
  # 1. Infested-to-infested G-function
  plot(
    r,
    G_infinf_values,
    type = "l",
    lwd = 2,
    col = "blue",
    xlab = "Distance (r)",
    ylab = "G_inf_inf",
    main = "G Function: Clustering of Infested Trees Around Infested Trees"
  )
  
  # 2. Cross-G function
  plot(
    r,
    G_cross_uninf_inf_values,
    type = "l",
    lwd = 2,
    col = "red",
    xlab = "Distance (r)",
    ylab = "G_cross_uninf_inf",
    main = "G Cross: Clustering of Infested Trees Around Uninfested Trees"
  )
  
  # 3. Nearest-infested-neighbor infestation probability (p_NN)
  plot(
    r,
    P_values_ratio,
    type = "l",
    lwd = 2,
    col = "darkorange",
    xlab = "Distance (r)",
    ylab = "P_infestation",
    main = "Infestation Probability Based on Clustering Rates"
  )
  
  ################################################################################################################
  ############ Save G-Function Evaluation Outputs ###############################################################
  ################################################################################################################
  
  # Save evaluated G-functions, distance values, and nearest-infested-neighbor probabilities
  G_eval_outputs <- list(
    r = r,
    G_infinf = G_infinf_values,
    G_uninf_inf = G_cross_uninf_inf_values,
    P_infestation = P_values_ratio
  )
  
  saveRDS(G_eval_outputs, G_eval_output_path_save)
  
  cat("Saved nearest-neighbor G-functions and p_NN to:", G_eval_output_path_save, "\n")
  
}
