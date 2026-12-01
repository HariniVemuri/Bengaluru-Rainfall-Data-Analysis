# ==============================================================================================================  # separator line
# STEP 11 (R): extremal coefficients of the annual maximum rainfall of the 29 KSNDMC stations                     # title
# Developed from: E:/MTech_project/MTech_Results/Extremal_coefficient/Extcoeff_1hrmax.R, Extcoeff_6hrmax.R,        # old scripts used as the reference
#                 Extcoeff_12hrmax.R, Extcoeff_18hr.R and Extremal_coefficient_code.R (24 h)                      # (24 h is Extremal_coefficient_code.R)
#
# WHAT THE OLD SCRIPTS DID (and this script repeats, in the same order)                                           # description
#   1. Read the annual maxima of the 29 stations (53 years) and the station coordinates.                          # step 1
#   2. Fit the max-stable models with constant margins and choose the correlation function by the lowest TIC.     # step 2
#   3. For that correlation function fit the 16 combinations of covariates of the location and the scale          # step 3
#      (1, lat, lon, lat + lon for each of the two) and choose the combination with the lowest TIC.              # step 3 continued
#   4. fmadogram(fitted = fit, which = "ext"): F-madogram and extremal coefficient of every station pair,         # step 4
#      written to Excel (the data of Figure 5).                                                                   # step 4 continued
#
# CHANGES (marked "<<< CHANGED" or "<<< NEW" at the end of the line)                                              # changes
#   - New input: the rolling annual maxima in Computations/03_Rolling_annual_maxima.                              # change 1
#   - Only the Extremal-t family is fitted (three correlation functions), as agreed in the one-week plan.         # change 2
#     The old scripts also fitted the Schlather, Brown-Resnick and geometric Gaussian families; add their names   # how to extend
#     to the vector "families" below if you want them back ("powexp", "whitmat", "cauchy", "brown", "gpowexp").    # names
#   - BOTH the correlation function and the covariates are chosen by the lowest TIC (nothing is fixed by hand).   # change 3
#   - A fit that fails is skipped (its TIC is NA) instead of stopping the script.                                 # change 4
#   - The distance of every pair is also given in km.                                                             # change 5
#   - The fitted model of each duration is saved (.rds) so that the max-stable step can use it without refitting. # change 6
#   - Removed: the univariate "TIC" block (it was an AIC from an L-moments fit; replaced by the Python step 6),   # removed 1
#     the maps and the shapefile block with random numbers (to be redone when the max-stable figures are made).   # removed 2
#
# OUTPUT (Computations/10_Extremal_coefficients/)                                                                 # outputs
#   Ext_Coeff_{d}hr.xlsx       distance (degrees and km), F-madogram, extremal coefficient of every pair          # file 1
#   TIC_correlation_function.xlsx   TIC of the three correlation functions (constant margins), every duration    # file 2
#   TIC_covariates.xlsx        TIC of the 16 covariate combinations, every duration, and which one was chosen    # file 3
#   maxstable_fit_{d}hr.rds    the fitted max-stable model                                                       # file 4
#
# NOT RUN. The script only writes files when YOU run it. There are 3 + 16 fits for each of the 5 durations, so   # warning
# it can take several hours.                                                                                      # warning continued
# ==============================================================================================================  # separator line

library(readxl)                                                                                                   # reading the Excel files
library(writexl)                                                                                                  # <<< CHANGED: writing the Excel files (the old scripts used write_xlsx without loading this package)
library(SpatialExtremes)                                                                                          # max-stable models, TIC, F-madogram

# ---- settings -----------------------------------------------------------------------------------------------  # section
base  <- "E:/MTech_project/MTech_Results/Final_plots/Paper/Theoritical and Applied Climatology/Computations/"        # <<< CHANGED: folder of all results
in03  <- paste0(base, "03_Rolling_annual_maxima/")                                                                # <<< NEW: folder of the rolling annual maxima
out10 <- paste0(base, "10_Extremal_coefficients/")                                                                # <<< NEW: output folder of this step
dir.create(out10, showWarnings = FALSE, recursive = TRUE)                                                         # <<< NEW: create the output folder if it does not exist
loc_file <- "E:/MTech_project/MTech Project/data/KSNMDC/KSNDMC_29TRG_Location.xlsx"                               # station coordinates (same file as the old scripts, now on E:)
durations <- c(1, 6, 12, 18, 24)                                                                                  # <<< CHANGED: durations of the old scripts (1, 6, 12, 18, 24 hours) in one loop
n_years <- 53                                                                                                     # number of annual maxima per station (1969-2021)
families <- c("tpowexp", "twhitmat", "tcauchy")                                                                   # <<< CHANGED: Extremal-t with three correlation functions (power exponential, Whittle-Matern, Cauchy)

cov_forms <- list("1" = y ~ 1, "lat" = y ~ lat, "lon" = y ~ lon, "lat+lon" = y ~ lat + lon)                       # <<< NEW: the four possible covariate forms of the location and of the scale (as in the old fit00 ... fit33)

cov_grid <- expand.grid(loc = names(cov_forms), scale = names(cov_forms), stringsAsFactors = FALSE)             # <<< CHANGED: the 16 combinations of location and scale covariates (now defined once, here, before the loop)
n_cov <- nrow(cov_grid)                                                                                           # <<< NEW: number of combinations (16)

# ---- station coordinates ---------------------------------------------------------------------------------------  # section
location <- read_excel(loc_file)                                                                                  # reading the Excel file with the 29 KSNDMC station locations
trg_ids <- location$TRG_ID                                                                                        # <<< NEW: station numbers, used to read the right files
location <- subset(location, select = -c(TRG_ID))                                                                 # remove the station number column (as in the old scripts)
colnames(location) <- c("lat", "lon")                                                                             # name the remaining columns latitude and longitude (as in the old scripts)
location <- as.matrix(location)                                                                                   # coordinates as a matrix (as in the old scripts)

# ---- function: read the annual maxima of one duration -------------------------------------------------------------  # section
read_amax <- function(d) {                                                                                        # <<< CHANGED: reads the 29 files of one duration (the old scripts read them with list.files)
  m <- matrix(NA_real_, nrow = n_years, ncol = length(trg_ids))                                                   # empty matrix: years x stations
  for (j in seq_along(trg_ids)) {                                                                                 # loop over the stations
    f <- paste0(in03, d, "hr/yp", trg_ids[j], "_", d, "hrmax.xlsx")                                               # <<< CHANGED: exact file name of the new annual maxima
    dat <- read_excel(f)                                                                                          # read the Excel file
    stopifnot(nrow(dat) == n_years)                                                                               # <<< NEW: stop if a file does not have 53 years
    m[, j] <- dat[[2]]                                                                                            # second column = RAINFALL (as in the old scripts: data[[1]][2])
  }                                                                                                               # end of the station loop
  colnames(m) <- trg_ids                                                                                          # station numbers as column names
  m                                                                                                               # give back the matrix
}                                                                                                                 # end of the function

# ---- function: fit one model and give back its TIC (NA if the fit fails) --------------------------------------------  # section
fit_tic <- function(Amax, fam, loc_form, scale_form) {                                                            # <<< NEW: one fit with its TIC
  fit <- tryCatch(fitmaxstab(Amax, location, cov.mod = fam, loc.form = loc_form,                                  # same call as the old scripts
                             scale.form = scale_form, shape.form = y ~ 1), error = function(e) NULL)              # a failed fit gives NULL
  if (is.null(fit)) return(list(fit = NULL, tic = NA_real_))                                                      # <<< NEW: failed fit
  list(fit = fit, tic = as.numeric(TIC(fit)))                                                                     # the fit and its TIC
}                                                                                                                 # end of the function

# ---- loop over the durations -----------------------------------------------------------------------------------  # section
tic_fam_rows <- list()                                                                                            # <<< NEW: rows of the table of the correlation functions
tic_cov_rows <- list()                                                                                            # <<< NEW: rows of the table of the covariates
for (d in durations) {                                                                                            # <<< CHANGED: one loop instead of five scripts
  cat("Duration", d, "h: reading data\n")                                                                         # <<< NEW: progress message
  Amax <- read_amax(d)                                                                                            # annual maxima of this duration (53 x 29), same name as in the old scripts

  # 1) correlation function: Extremal-t with constant margins, lowest TIC (old: fit6, fit7, fit8 and TIC(...))
  tic_fam <- sapply(families, function(fam) fit_tic(Amax, fam, cov_forms[["1"]], cov_forms[["1"]])$tic)           # <<< CHANGED: TIC of each correlation function with constant margins
  print(tic_fam)                                                                                                  # show the TIC values (as the old scripts did)
  best_fam <- families[which.min(tic_fam)]                                                                        # <<< CHANGED: the lowest TIC is the best correlation function (the old scripts: chosen by hand)
  tic_fam_rows[[as.character(d)]] <- data.frame(duration_h = d, family = families, TIC = as.numeric(tic_fam),     # <<< NEW: rows for the table of the correlation functions
                                                chosen = families == best_fam)                                    # <<< NEW: which one was chosen

  # 2) covariates: 16 combinations for the chosen correlation function, lowest TIC (old: fit00 ... fit33)
  # (cov_grid and n_cov, the 16 combinations, are defined before the loop, in the settings)                 # <<< CHANGED: the 16 combinations of location and scale covariates
  fits <- vector("list", n_cov)                                                                              # <<< NEW: list for the 16 fits
  tic_cov <- rep(NA_real_, n_cov)                                                                            # <<< NEW: vector for the 16 TIC values
  for (i in seq_len(n_cov)) {                                                                                # loop over the 16 combinations
    r <- fit_tic(Amax, best_fam, cov_forms[[cov_grid$loc[i]]], cov_forms[[cov_grid$scale[i]]])                            # fit this combination
    fits[[i]] <- r$fit                                                                                            # keep the fit
    tic_cov[i] <- r$tic                                                                                           # keep the TIC
    cat("  location", cov_grid$loc[i], "| scale", cov_grid$scale[i], "| TIC", tic_cov[i], "\n")                          # <<< NEW: progress message
  }                                                                                                               # end of the loop over the combinations
  i_best <- which.min(tic_cov)                                                                                    # <<< CHANGED: the lowest TIC is the best covariate combination (the old scripts: chosen by hand)
  fit <- fits[[i_best]]                                                                                           # the best model: correlation function and covariates
  tic_cov_rows[[as.character(d)]] <- data.frame(duration_h = d, family = best_fam,                                # <<< NEW: rows for the table of the covariates
                                                loc = cov_grid$loc, scale = cov_grid$scale, TIC = tic_cov,                # <<< NEW: the 16 combinations and their TIC
                                                chosen = seq_len(n_cov) == i_best)                           # <<< NEW: which one was chosen
  print(fit)                                                                                                      # show the fitted parameters in the console

  # 3) F-madogram and extremal coefficient of every station pair (old: fmadogram(fitted = fit, which = "ext"))
  fm <- fmadogram(fitted = fit, which = "ext")                                                                    # plots the extremal coefficient and returns the values of all pairs
  fm <- as.matrix(fm)                                                                                             # <<< NEW: make sure it is a matrix
  res <- data.frame(distance_deg = fm[, 1], fmado = fm[, 2], ext_coeff = fm[, 3])                                 # <<< CHANGED: distance (degrees), F-madogram and extremal coefficient with clear names

  # 4) distance of every pair in km (the old Figure 5 needed it by hand)
  lat0 <- mean(location[, "lat"])                                                                                 # <<< NEW: mean latitude of the stations
  xk <- (location[, "lon"] - mean(location[, "lon"])) * 111.32 * cos(lat0 * pi / 180)                             # <<< NEW: east-west position in km (111.32 km per degree of longitude at the equator, shrunk by cos(latitude))
  yk <- (location[, "lat"] - lat0) * 110.57                                                                       # <<< NEW: north-south position in km (110.57 km per degree of latitude)
  d_km  <- as.vector(dist(cbind(xk, yk)))                                                                         # <<< NEW: distance of every pair in km, in the order of dist()
  d_deg <- as.vector(dist(location))                                                                              # <<< NEW: distance of every pair in degrees, in the same order
  if (length(d_deg) == nrow(res) && isTRUE(all.equal(d_deg, res$distance_deg, tolerance = 1e-8))) {               # <<< NEW: check that the pairs of fmadogram are in the order of dist()
    res$distance_km <- d_km                                                                                       # <<< NEW: pairs match, so the km distances can be attached
  } else {                                                                                                        # <<< NEW: the order is different
    warning("The order of the pairs differs from dist(); distance_km is approximated as 111 km per degree.")      # <<< NEW: tell the user
    res$distance_km <- res$distance_deg * 111                                                                     # <<< NEW: rough conversion
  }                                                                                                               # <<< NEW: end of the check

  write_xlsx(res, paste0(out10, "Ext_Coeff_", d, "hr.xlsx"))                                                      # <<< CHANGED: save the extremal coefficients (old: Ext_Coeff_1hr.xlsx etc. on D:)
  saveRDS(fit, paste0(out10, "maxstable_fit_", d, "hr.rds"))                                                      # <<< NEW: save the fitted model for the max-stable step
  cat("Duration", d, "h done: family", best_fam, "| location", cov_grid$loc[i_best], "| scale", cov_grid$scale[i_best], "\n")  # <<< NEW: progress message
}                                                                                                                 # end of the duration loop

write_xlsx(do.call(rbind, tic_fam_rows), paste0(out10, "TIC_correlation_function.xlsx"))                          # <<< NEW: save the TIC of the correlation functions
write_xlsx(do.call(rbind, tic_cov_rows), paste0(out10, "TIC_covariates.xlsx"))                                    # <<< NEW: save the TIC of the covariate combinations
