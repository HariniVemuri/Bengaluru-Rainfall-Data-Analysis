# Bengaluru Rainfall Data Analysis

Data and code for the study of short-duration extreme rainfall in Bangalore, India, using temporal scaling (scale invariance) and spatial extreme value modelling (max-stable processes).

> Manuscript: "Characterizing Urban Rainfall Extremes Using Temporal Scaling and Spatial Extreme Value Modeling for Bangalore, India", submitted to Theoretical and Applied Climatology. 

## Study summary

- **Area:** Bangalore city, India.
- **Stations:** 31 in total.
  - 29 KSNDMC rain gauges, named `yp<ID>`, for example `yp99`. These series are reconstructed from the two IMD stations (Joseph et al. 2022) and are not direct observations.
  - 2 IMD stations: `imd5` is IMD 43295 and `imd6` is IMD 43296.
- **Record:** hourly rainfall, 1 January 1969 to 31 December 2021 (53 years), in mm.
- **Methods:** KNN temporal disaggregation to fill gaps; univariate GEV fits; scaling tests and scale-invariance disaggregation to sub-hourly durations; extremal coefficients; max-stable models (Extremal-t) with latitude and longitude as covariates; return levels for the max-stable and station-wise GEV models.

## Repository contents

### Data

| File | Description |
| `02_Hourly_series_1.zip`, `02_Hourly_series_2.zip`, `02_Hourly_series_3.zip` | Hourly rainfall of the 31 stations after gap-filling, one CSV per station (`<station>_hourly.csv`), split into three zip files. Columns: `Date`, `RAINFALL` (mm), `source` (`observed`, `KNN_filled` or `dry_assumed`). |
| `03_Annual_maximaum_Series.zip` | Annual maximum rainfall depth (mm) for durations of 1, 2, 3, 6, 9, 12, 15, 18, 21 and 24 h. One folder per duration (`1hr` … `24hr`) with one Excel file per station (`<station>_<N>hrmax.xlsx`; columns `Date`, `RAINFALL`, `pct_valid_windows`). `annual_maxima_summary.csv` gives the number of years and the maximum for every station and duration. |
| `Annual_maxima_15min.xlsx` | Annual maxima of observed 15-minute KSNDMC records, 2010–2020 (sheets `Annual_maxima`, `Coverage`, `Valid_years`, `Largest_steps`, `Data_checks`). Years with at least 85% valid records are marked valid. Six stations (`yp99`, `yp680`, `yp684`, `yp801`, `yp890`, `yp1031`) with 9–11 valid years were used for the comparison with the scale-invariance return levels. |

### Results included

| File | Description |
| `IMD5 return_levels.xlsx`, `IMD5 return_intensity.xlsx` | Sub-hourly return levels (mm) and intensities (mm/h) of IMD station 43295 (`imd5`) from the scale-invariance method. Rows are return periods (2–100 years) and columns are durations. |
| `Return_levels_MS_vs_GEV.xlsx` | Return levels of the max-stable model and of the station-wise GEV for T = 10, 25, 50 and 100 years at durations of 1, 6, 12, 18 and 24 h. Sheet `Station_levels` has one row per station, duration and return period. Sheet `Summary` has the ratio max-stable / GEV. |

### Code

| Script | Purpose | Main output |
| `KNN_temporal_disaggregation.py` | KNN disaggregation of daily rainfall to hourly values to fill gaps, with an NSE test on a 0.8/0.2 split | filled hourly series, `KNN_NSE_summary.xlsx` |
| `06_univariate_GEV_fit.py` | Maximum-likelihood GEV fit for every station and duration, with four starting values and the best likelihood kept | `GEV_fit_all_stations.xlsx`, `<station> parameters.xlsx` |
| `07_scaling_test.py` | Non-central moments, log–log scaling lines, scaling exponent and QQ comparison for every station | `Beta_all_stations.xlsx`, NCM tables and plots |
| `08_scaling_summary_figure.py` | Summary figure of the scaling tests | `Fig_scaling_summary.png` |
| `Extremal_coefficient_new.R` | F-madogram and extremal coefficients; Extremal-t max-stable models with correlation function and covariates chosen by the lowest TIC | `Ext_Coeff_<N>hr.xlsx`, `TIC_*.xlsx`, `maxstable_fit_<N>hr.rds` |
| `Export_maxstable_coefficients.R` | Coefficients and equations of the best max-stable model for each duration | `MaxStable_coefficients.xlsx` |
| `Return_levels_maxstable_vs_GEV.R` | Return levels of the max-stable model and the station-wise GEV | `Return_levels_MS_vs_GEV.xlsx` |

## Workflow

1. `KNN_temporal_disaggregation.py` fills the gaps in the hourly series (requires the daily and hourly source tables, which are not included).
2. Hourly series are converted to rolling annual maxima (provided in `03_Annual_maximaum_Series.zip`).
3. `06_univariate_GEV_fit.py` fits the GEV for every station and duration.
4. `07_scaling_test.py` tests scaling and gives the scaling exponent; `08_scaling_summary_figure.py` plots the summary.
5. `Extremal_coefficient_new.R` computes the extremal coefficients and fits the max-stable models (several hours of computing time).
6. `Export_maxstable_coefficients.R` exports the coefficients.
7. `Return_levels_maxstable_vs_GEV.R` compares the two models.

## How to run

1. Unzip the data. Place the annual maxima in a folder `03_Rolling_annual_maxima/` with one subfolder per duration, as the scripts expect, and the hourly series in `02_Hourly_series/`.
2. Edit the path settings at the top of each script (`BASE`, `TABLE_DIR`, `IMD_DIR`, `loc_file`). They are currently set to a local Windows folder.
3. Run the scripts in the order above.

**Requirements**
- Python: numpy, pandas, scipy, matplotlib, openpyxl.
- R: SpatialExtremes, readxl, writexl.

## Conventions

- Rainfall depth is in mm for the stated duration. Intensities are in mm/h.
- In `GEV_fit_all_stations.xlsx` the `Shape` column is the scipy parameter *c*, which has the opposite sign of the usual GEV shape ξ (ξ = −c).
- Maxima are taken as rolling windows within each calendar year.

## Data sources

- IMD station and gridded data: https://www.imdpune.gov.in/lrfindex.php and https://dsp.imdpune.gov.in/
- KSNDMC data: https://www.ksndmc.org/ReportHomePage.aspx
- The KSNDMC hourly series are reconstructed from two IMD stations following Joseph et al. (2022), *Water* 14:3900, https://doi.org/10.3390/w14233900.

## Contact

Vemuri Harini, Interdisciplinary Centre for Water Research, Indian Institute of Science, Bengaluru.
