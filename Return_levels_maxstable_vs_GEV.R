# ==================================================================================================================  # separator
# STEP 12 (R): return levels of the max-stable model and of the univariate GEV at T = 10, 25, 50 and 100 years     # title
# (Answer to Reviewer 1, comment 5.)                                                                               # purpose
#                                                                                                                  # blank
# Nothing is refitted.                                                                                             # note
#   - max-stable return levels: from the saved best models maxstable_fit_{d}hr.rds (Computations/10_...).          # source 1
#     At every station the location, scale and shape are taken from the fitted covariate equations (raw latitude   # how
#     and longitude in degrees) and the GEV quantile is computed.                                                   # how
#   - univariate GEV return levels: from GEV_fit_all_stations.xlsx (Computations/05_...), station by station.      # source 2
#     'Shape' in that file is scipy's c, so the usual shape is xi = -c.                                             # sign convention
# Return level (mm, depth of the duration d):  z_T = mu + sigma/xi * ((-log(1 - 1/T))^(-xi) - 1).                  # formula
# The two sets are compared with each other. Observed data cannot validate T = 50 and 100 with 53 years.           # limit
#                                                                                                                  # blank
# OUTPUT (Computations/12_Return_levels_comparison/)                                                               # outputs
#   Return_levels_MS_vs_GEV.xlsx  sheet "Station_levels": station, duration, T, GEV and max-stable return levels,  # sheet 1
#                                                         their ratio and the shape of each model                  # sheet 1
#                                 sheet "Summary": per duration and T, the ratio max-stable / GEV                  # sheet 2
#                                                  (minimum, median, maximum over the 29 stations)                 # sheet 2
#                                                                                                                  # blank
# NEW SCRIPT. NOT RUN: it only reads files and writes the one Excel file when YOU run it. No model is fitted.     # warning
# ==================================================================================================================  # separator

library(readxl)                                                                                                   # reading the Excel files
library(writexl)                                                                                                  # writing the Excel file
library(SpatialExtremes)                                                                                          # needed to read the saved max-stable fits

# ---- settings -----------------------------------------------------------------------------------------------  # section
base  <- "E:/MTech_project/MTech_Results/Final_plots/Paper/Theoritical and Applied Climatology/Computations/"        # folder of all results
in05  <- paste0(base, "05_Univariate_GEV_MLE/GEV_fit_all_stations.xlsx")                                          # univariate GEV fits of all stations
in10  <- paste0(base, "10_Extremal_coefficients/")                                                                # folder with the saved max-stable fits
out12 <- paste0(base, "12_Return_levels_comparison/")                                                             # output folder
dir.create(out12, showWarnings = FALSE, recursive = TRUE)                                                         # create it if needed
loc_file <- "E:/MTech_project/MTech Project/data/KSNMDC/KSNDMC_29TRG_Location.xlsx"                               # station coordinates (same file as the fitting script)
durations <- c(1, 6, 12, 18, 24)                                                                                  # durations of the max-stable fits
Tset <- c(10, 25, 50, 100)                                                                                        # return periods (years)

# ---- station coordinates (same order as the columns of the annual maxima in the fitting script) -------------------  # section
location <- read_excel(loc_file)                                                                                  # read the station file
trg_ids <- location$TRG_ID                                                                                        # station numbers
coords <- as.data.frame(subset(location, select = -c(TRG_ID)))                                                    # remove the station number column (as in the fitting script)
colnames(coords) <- c("lat", "lon")                                                                             # same names as the fitting script
stations <- paste0("yp", trg_ids)                                                                                 # station names as in the GEV file (yp99, yp680, ...)

# ---- functions ------------------------------------------------------------------------------------------------  # section
gev_rl <- function(T, mu, sigma, xi) {                                                                            # GEV return level for return period T
  y <- -log(1 - 1 / T)                                                                                            # reduced variate
  ifelse(abs(xi) < 1e-8, mu - sigma * log(y), mu + sigma / xi * (y^(-xi) - 1))                                    # xi = 0 is the Gumbel case
}                                                                                                                 # end of the function

term_names <- function(form) c("1", attr(terms(form), "term.labels"))                                             # intercept, then covariates of a formula

linear_par <- function(est, prefix, tn, coords) {                                                                 # location or scale at every station from its coefficients
  out <- rep(0, nrow(coords))                                                                                     # start at zero
  for (k in seq_along(tn)) {                                                                                      # loop over the terms
    cf <- est[paste0(prefix, k)]                                                                                  # coefficient k
    out <- out + cf * (if (tn[k] == "1") 1 else coords[[tn[k]]])                                                  # intercept or covariate times coefficient
  }                                                                                                               # end of the loop
  out                                                                                                             # values at the stations
}                                                                                                                 # end of the function

# ---- read the univariate GEV fits ----------------------------------------------------------------------------  # section
gev_fit <- as.data.frame(read_excel(in05))                                                                        # Station, Duration_h, Shape (scipy c), Location, Scale, ...

# ---- loop over durations ------------------------------------------------------------------------------------  # section
rows <- list()                                                                                                    # result rows
for (d in durations) {                                                                                            # loop over the durations
  fit <- readRDS(paste0(in10, "maxstable_fit_", d, "hr.rds"))                                                     # saved best max-stable model
  est <- fit$param                                                                                                # fitted parameters
  mu_ms    <- linear_par(est, "locCoeff",   term_names(fit$loc.form),   coords)                                   # max-stable location at the 29 stations
  sigma_ms <- linear_par(est, "scaleCoeff", term_names(fit$scale.form), coords)                                   # max-stable scale at the 29 stations
  xi_ms    <- rep(as.numeric(est["shapeCoeff1"]), nrow(coords))                                                   # max-stable shape (constant)
  g <- gev_fit[gev_fit$Duration_h == d, ]                                                                         # univariate GEV fits of this duration
  g <- g[match(stations, g$Station), ]                                                                            # same station order as the coordinates
  stopifnot(!any(is.na(g$Station)))                                                                               # stop if a station is missing
  xi_gev <- -g$Shape                                                                                              # usual shape xi = -c (scipy convention)
  for (T in Tset) {                                                                                               # loop over the return periods
    z_gev <- gev_rl(T, g$Location, g$Scale, xi_gev)                                                               # univariate GEV return level (mm)
    z_ms  <- gev_rl(T, mu_ms, sigma_ms, xi_ms)                                                                    # max-stable return level (mm)
    rows[[length(rows) + 1]] <- data.frame(Station = stations, Duration_h = d, T_years = T,                       # one row per station
                                           GEV_return_level_mm = z_gev, MaxStable_return_level_mm = z_ms,         # the two return levels
                                           Ratio_MS_over_GEV = z_ms / z_gev,                                      # their ratio
                                           xi_GEV = xi_gev, xi_MaxStable = xi_ms)                                 # shape of each model
  }                                                                                                               # end of the loop over T
  cat("Duration", d, "h done\n")                                                                                  # progress message
}                                                                                                                 # end of the loop over durations

res <- do.call(rbind, rows)                                                                                       # all rows together

# ---- summary: ratio max-stable / GEV over the 29 stations ------------------------------------------------------  # section
key <- unique(res[, c("Duration_h", "T_years")])                                                                  # every duration and return period
summ <- do.call(rbind, lapply(seq_len(nrow(key)), function(i) {                                                   # one row per combination
  s <- res[res$Duration_h == key$Duration_h[i] & res$T_years == key$T_years[i], ]                                 # the 29 stations of this combination
  data.frame(Duration_h = key$Duration_h[i], T_years = key$T_years[i],                                            # duration and return period
             Ratio_min = min(s$Ratio_MS_over_GEV), Ratio_median = median(s$Ratio_MS_over_GEV),                    # minimum and median ratio
             Ratio_max = max(s$Ratio_MS_over_GEV))                                                                # maximum ratio
}))                                                                                                               # end of the summary

write_xlsx(list(Station_levels = res, Summary = summ), paste0(out12, "Return_levels_MS_vs_GEV.xlsx"))            # save both sheets
print(summ)                                                                                                       # show the summary in the console
