# -*- coding: utf-8 -*-                                                                   # file encoding line (Spyder default header)
"""
STEP 6: univariate GEV fit (maximum likelihood) for every station and every duration.

Based on: E:/MTech_project/Miniproject/Scale Invariance method.ipynb  (cell 2, the part that calls gev.fit)
Same fitting call as the notebook:  shape, loc, scale = gev.fit(annual maxima)   (scipy, maximum likelihood)
REFIT (added after the first run): three fits (yp2300 24 h, yp2306 24 h, imd5 3 h) ended in a poor solution.
Every fit is therefore tried from 4 starting points (scipy default + shape -0.2, 0, +0.2) and the fit with the
HIGHEST log-likelihood is kept. If the default start is as good as the others, the default result is kept.

Stations : 29 KSNDMC stations + 2 IMD stations (imd5 = 43295, imd6 = 43296)
Durations: 1, 2, 3, 6, 9, 12, 15, 18, 21, 24 hours (all 10 for every station)
Input    : Computations/03_Rolling_annual_maxima/{d}hr/{station}_{d}hrmax.xlsx   (column RAINFALL)

OUTPUT (Computations/05_Univariate_GEV_MLE/)
  - "{station} parameters.xlsx"   one file per station, same layout as the notebook:
                                  rows = duration (Hour), columns = Shape, Location, Scale
  - GEV_fit_all_stations.xlsx     all stations and durations in one table, with the number of years,
                                  the log-likelihood and the AIC of every fit (AIC = 2*3 - 2*logL)

SHAPE CONVENTION: 'Shape' is scipy's c, exactly as in the notebook. It has the OPPOSITE sign of the usual
shape xi of the GEV (xi = -c). A heavy upper tail therefore appears as a NEGATIVE Shape here.

NOT INCLUDED (next step): the non-central moments, the scaling exponent and the plots of the notebook.

HOW TO READ THIS FILE
  - Every line carries a comment.
  - "# <<< CHANGED" = line differs from the notebook;  "# <<< NEW" = line that did not exist in the notebook.
  - Search for  <<<  in Spyder (Ctrl+F) to jump through every change.

NOT RUN. The script only writes files when YOU run it.
"""

# %% 1. IMPORTS ----------------------------------------------------------------------------------------------
import os                                                                                 # <<< NEW: creating the output folder
import numpy as np                                                                        # arrays and the log-likelihood sum
import pandas as pd                                                                       # reading the Excel files, writing the tables
from scipy.stats import genextreme as gev                                                 # GEV distribution of scipy (same import as the notebook)

# %% 2. SETTINGS ---------------------------------------------------------------------------------------------
BASE = "E:/MTech_project/MTech_Results/Final_plots/Paper/Theoritical and Applied Climatology/Computations/"  # <<< CHANGED: folder of all results (the notebook used D:/IISC notes/...)
IN03 = BASE + "03_Rolling_annual_maxima/"                                                 # <<< CHANGED: folder of the new rolling annual maxima
OUT05 = BASE + "05_Univariate_GEV_MLE/"                                                   # <<< CHANGED: folder for the fitted parameters
DURATIONS = (1, 2, 3, 6, 9, 12, 15, 18, 21, 24)                                           # durations in hours (same list as the notebook for KSNDMC stations)
K_PAR = 3                                                                                 # <<< NEW: number of GEV parameters (shape, location, scale), used in the AIC
C_STARTS = (-0.2, 0.0, 0.2)                                                               # <<< NEW: starting values of the shape (scipy c) for the refit, in addition to the scipy default start

trgcode = (99, 680, 684, 801, 890, 1018, 1024, 1031, 1035, 1050, 2300, 2301, 2302, 2303, 2304, 2305,
           2306, 2307, 2308, 2309, 2310, 2314, 2315, 2316, 2317, 2318, 2323, 2364, 2365)  # the 29 KSNDMC stations (same list as the notebook)
STATIONS = ['yp' + str(tc) for tc in trgcode] + ['imd5', 'imd6']                          # <<< CHANGED: file prefixes of the 29 KSNDMC stations and the 2 IMD stations

# %% 3. FIT EVERY STATION AND DURATION --------------------------------------------------------------------------
def best_fit(x):                                                                          # <<< NEW: fits the GEV from several starting points and keeps the best fit
    cands = []                                                                            # <<< NEW: list of candidate fits (name, shape, loc, scale, log-likelihood)
    s0 = gev.fit(x)                                                                       # <<< NEW: candidate 1 = the scipy default start (the call used in the notebook and in the first run)
    cands.append(('default', s0[0], s0[1], s0[2], np.sum(gev.logpdf(x, *s0))))            # <<< NEW: store it with its log-likelihood
    scale0 = np.std(x, ddof=1) * np.sqrt(6) / np.pi                                       # <<< NEW: starting scale from the Gumbel moment relation (sd * sqrt(6) / pi)
    loc0 = np.mean(x) - 0.5772 * scale0                                                   # <<< NEW: starting location from the Gumbel moment relation (mean - 0.5772 * scale)
    for c0 in C_STARTS:                                                                   # <<< NEW: loop over the starting shapes
        try:                                                                              # <<< NEW: a start may fail to converge; then it is simply skipped
            s = gev.fit(x, c0, loc=loc0, scale=scale0)                                    # <<< NEW: maximum-likelihood fit started from (c0, loc0, scale0)
            cands.append(('c=' + str(c0), s[0], s[1], s[2], np.sum(gev.logpdf(x, *s))))   # <<< NEW: store it with its log-likelihood
        except Exception:                                                                 # <<< NEW: any numerical failure of this start
            pass                                                                          # <<< NEW: ignore this start
    best = cands[0]                                                                       # <<< NEW: start with the default fit as the current best
    for cd in cands[1:]:                                                                  # <<< NEW: compare it with the other candidates
        if np.isfinite(cd[4]) and (not np.isfinite(best[4]) or cd[4] > best[4] + 1e-6):   # <<< NEW: a candidate wins only if its log-likelihood is clearly higher, so ties keep the default
            best = cd                                                                     # <<< NEW: new best candidate
    return best                                                                           # <<< NEW: give back (start used, shape, loc, scale, log-likelihood)


os.makedirs(OUT05, exist_ok=True)                                                         # <<< NEW: create the output folder if needed
rows = []                                                                                 # <<< NEW: one row per station and duration for the combined table
for st in STATIONS:                                                                       # loop over stations (the notebook looped over trgcode)
    par = pd.DataFrame(0.0, columns=['Shape', 'Location', 'Scale'], index=DURATIONS)      # table of parameters of this station, one row per duration (as in the notebook)
    par.index.name = 'Hour'                                                               # <<< NEW: name of the index, the notebook reads it later as 'Hour'
    for d in DURATIONS:                                                                   # loop over durations
        data = pd.read_excel(IN03 + str(d) + 'hr/' + st + '_' + str(d) + 'hrmax.xlsx')    # <<< CHANGED: annual maxima of this station and duration (new location)
        x = data['RAINFALL'].dropna().to_numpy()                                          # <<< CHANGED: annual maxima as an array, years without a value are dropped
        start, shape, loc, scale, logl = best_fit(x)                                      # <<< CHANGED: maximum-likelihood GEV fit from several starting points; the best one is kept (the notebook used one call, gev.fit(x))
        par.loc[d, 'Shape'] = shape                                                       # <<< CHANGED: store the shape (scipy convention, as in the notebook)
        par.loc[d, 'Location'] = loc                                                      # <<< CHANGED: store the location
        par.loc[d, 'Scale'] = scale                                                       # <<< CHANGED: store the scale
        aic = 2 * K_PAR - 2 * logl                                                        # <<< NEW: AIC = 2k - 2 lnL (infinite when lnL = -infinity)
        rows.append({'Station': st, 'Duration_h': d, 'n_years': len(x),                   # <<< NEW: row for the combined table
                     'Shape': shape, 'Location': loc, 'Scale': scale,                     # <<< NEW: the three fitted parameters
                     'logLik': logl, 'AIC': aic, 'Start_used': start})                    # <<< NEW: log-likelihood and AIC of the fit, and which starting point gave the best fit ('default' = scipy default)
    par.to_excel(OUT05 + st + ' parameters.xlsx')                                         # <<< CHANGED: save the parameters of this station (same layout as the notebook)
    print(st, 'done')                                                                     # <<< NEW: progress message

# %% 4. COMBINED TABLE ---------------------------------------------------------------------------------------------
fits = pd.DataFrame(rows)                                                                 # <<< NEW: all fits in one table
fits.to_excel(OUT05 + 'GEV_fit_all_stations.xlsx', index=False)                           # <<< NEW: save the combined table
bad = fits[~np.isfinite(fits['AIC'])]                                                     # <<< NEW: fits whose AIC is infinite (the problem raised in Reviewer 1, comment 2)
print('Fits with an infinite AIC:', len(bad), 'of', len(fits))                            # <<< NEW: how many there are
print(bad)                                                                                # <<< NEW: which station and duration they are
