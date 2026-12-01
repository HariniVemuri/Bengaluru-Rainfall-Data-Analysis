# ==================================================================================================================  # separator
# STEP 11b (R): export the coefficients of the best max-stable model of every duration (for Table 4)              # title
# Reads the fitted models saved by Extremal_coefficient_new.R (maxstable_fit_{d}hr.rds). Nothing is refitted.      # what it does
#                                                                                                                  # blank
# OUTPUT (Computations/10_Extremal_coefficients/)                                                                  # outputs
#   MaxStable_coefficients.xlsx   sheet "Coefficients": one row per parameter (estimate, standard error, z)         # sheet 1
#                                 sheet "Equations": the location and scale equations of every duration as text   # sheet 2
#                                                                                                                  # blank
# NOT RUN. The script only writes the file when YOU run it. It does not fit any model.                            # warning
# ==================================================================================================================  # separator

library(SpatialExtremes)                                                                                          # needed to read the fitted objects
library(writexl)                                                                                                  # writing the Excel file

base  <- "E:/MTech_project/MTech_Results/Final_plots/Paper/Theoritical and Applied Climatology/Computations/"        # folder of all results
out10 <- paste0(base, "10_Extremal_coefficients/")                                                                # folder with the saved fits
durations <- c(1, 6, 12, 18, 24)                                                                                  # same durations as the fitting script

# ---- function: the terms of a covariate formula, in the order of the coefficients ---------------------------------  # section
term_names <- function(form) {                                                                                    # e.g. y ~ lat + lon gives "1", "lat", "lon"
  c("1", attr(terms(form), "term.labels"))                                                                        # intercept first, then the covariates
}                                                                                                                 # end of the function

coef_rows <- list()                                                                                               # rows of the coefficient table
eq_rows   <- list()                                                                                               # rows of the equation table
for (d in durations) {                                                                                            # loop over the durations
  fit <- readRDS(paste0(out10, "maxstable_fit_", d, "hr.rds"))                                                    # saved best model of this duration
  est <- fit$param                                                                                                # all fitted parameters (named vector)
  se  <- tryCatch(fit$std.err[names(est)], error = function(e) rep(NA_real_, length(est)))                        # standard errors (NA if not stored)
  if (is.null(se) || all(is.na(se))) {                                                                            # if not stored under that name
    se <- tryCatch(sqrt(diag(fit$var.cov))[names(est)], error = function(e) rep(NA_real_, length(est)))          # use the variance-covariance matrix instead
  }                                                                                                               # end of the check
  nm <- names(est)                                                                                                # parameter names (locCoeff1, scaleCoeff1, DoF, range, smooth, ...)
  lf <- term_names(fit$loc.form)                                                                                  # covariate terms of the location
  sf <- term_names(fit$scale.form)                                                                                # covariate terms of the scale
  term <- rep("", length(nm))                                                                                     # covariate term belonging to every parameter
  for (k in seq_along(nm)) {                                                                                      # loop over the parameters
    if (grepl("^locCoeff", nm[k]))   term[k] <- lf[as.integer(sub("locCoeff", "", nm[k]))]                        # location coefficient: intercept, lat or lon
    if (grepl("^scaleCoeff", nm[k])) term[k] <- sf[as.integer(sub("scaleCoeff", "", nm[k]))]                      # scale coefficient: intercept, lat or lon
  }                                                                                                               # end of the loop
  coef_rows[[as.character(d)]] <- data.frame(duration_h = d, correlation_function = fit$cov.mod,                  # one row per parameter
                                             parameter = nm, covariate_term = term, estimate = as.numeric(est),   # estimate
                                             std_error = as.numeric(se), z = as.numeric(est) / as.numeric(se),    # standard error and estimate / standard error
                                             TIC = as.numeric(TIC(fit)))                                           # TIC of the model

  mk <- function(prefix, tn) {                                                                                    # builds "a + b*lat + c*lon" from the coefficients
    v <- est[paste0(prefix, seq_along(tn))]                                                                       # the coefficients of this parameter
    paste0(format(v[1], digits = 4), if (length(tn) > 1) paste0(" + ", paste0(format(v[-1], digits = 4), "*", tn[-1], collapse = " + ")) else "")   # intercept plus covariate terms
  }                                                                                                               # end of the function
  eq_rows[[as.character(d)]] <- data.frame(duration_h = d, correlation_function = fit$cov.mod,                    # one row per duration
                                           location = mk("locCoeff", lf), scale = mk("scaleCoeff", sf),           # location and scale equations
                                           shape = format(est["shapeCoeff1"], digits = 4))                        # constant shape
  cat("Duration", d, "h done\n")                                                                                  # progress message
}                                                                                                                 # end of the loop

write_xlsx(list(Coefficients = do.call(rbind, coef_rows), Equations = do.call(rbind, eq_rows)),                  # two sheets in one workbook
           paste0(out10, "MaxStable_coefficients.xlsx"))                                                          # save
