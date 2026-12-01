# -*- coding: utf-8 -*-                                                                   # file encoding line (Spyder default header)
"""
KNN temporal disaggregation (daily -> hourly) used to fill gaps in the hourly rainfall series.

Updated from: E:/MTech_project/Miniproject/KNN method.ipynb
Updated to follow the Methodology of the manuscript (steps 1-9 and the 0.8 split / NSE test).

HOW TO READ THIS FILE
  - Every line carries a comment.
  - Lines that were changed compared with the Jupyter notebook end with   # <<< CHANGED
  - Lines that did not exist in the notebook end with                     # <<< NEW
  - Lines of the notebook that were dropped are listed in the block "REMOVED FROM THE NOTEBOOK" below.
  - Use Spyder's Find (Ctrl+F) and search for  <<<  to jump through every change.
  - Lines without a <<< marker are the same as in the notebook (only comments were added).

REMOVED FROM THE NOTEBOOK
  - import random                         (replaced by a numpy random generator)
  - t_cols, test_position, k_min, k_max   (not needed any more; the neighbours are now drawn with weights)
  - the in-loop pandas distance loop      (replaced by one vectorised line, same numbers)
  - eps drawn once for all days           (now drawn separately for every day and every hour)

NOT RUN. The script only writes files when YOU run it.
"""

# %% 1. IMPORTS ----------------------------------------------------------------------------------------------
import os                                                                                 # <<< NEW: used to create the output folder
import numpy as np                                                                        # numerical arrays and random numbers
import pandas as pd                                                                       # reading / writing the Excel tables
from pandas import DataFrame                                                              # DataFrame class (as in the notebook)
import math                                                                               # math module (as in the notebook)
from math import sqrt                                                                     # square root, used for k = sqrt(N)

# %% 2. SETTINGS ---------------------------------------------------------------------------------------------
HOUR_COLS = ['hr1', 'hr2', 'hr3', 'hr4', 'hr5', 'hr6', 'hr7', 'hr8', 'hr9', 'hr10', 'hr11', 'hr12',
             'hr13', 'hr14', 'hr15', 'hr16', 'hr17', 'hr18', 'hr19', 'hr20', 'hr21', 'hr22', 'hr23', 'hr24']  # <<< CHANGED: the 24 hourly column names written once instead of in every line (no change in logic)
OUT_COLS = HOUR_COLS + ['daily']                                                          # <<< CHANGED: hourly columns plus the daily total (same list as the notebook)
PROB_MC = 0.4                                                                             # kept from the notebook; NOT used by any step of the method
PC = 0.1                                                                                  # probability of crossover, Pc (manuscript step 6)
PM = 0.01                                                                                 # probability of mutation, Pm (manuscript step 7)
SPLIT_RATIO = 0.8                                                                         # 80 % of gap-free days for training, 20 % for testing
N_RESAMPLES = 50                                                                          # <<< NEW: number of random resampling sequences tried; the manuscript does not give this number, YOU decide it
BASE_SEED = 2024                                                                          # <<< NEW: first random seed; sequence r uses seed BASE_SEED + r so the chosen sequence can be repeated
SPLIT_SEED = 1                                                                            # <<< NEW: seed of the 0.8/0.2 split so the split can be repeated

TABLE_DIR = "E:/MTech_project/MTech Project/data/KSNMDC/table/"                           # <<< CHANGED: folder of the KSNDMC tables (notebook used D:/IISC notes/...); CHECK this path before running
IMD_DIR = "E:/MTech_project/MTech Project/data/IMD station data/"                         # <<< CHANGED: folder of the IMD station tables (notebook used D:/IISC notes/...); CHECK this path before running
OUT_DIR = "E:/MTech_project/MTech_Results/Final_plots/Paper/Theoritical and Applied Climatology/Computations/01_KNN_gap_filling/"  # <<< CHANGED: ALL KNN results (filled files, copies of the gap days, NSE summary) are now saved here

trgcode = (99, 680, 684, 801, 890, 1018, 1024, 1031, 1035, 1050, 2300, 2301, 2302, 2303, 2304, 2305,
           2306, 2307, 2308, 2309, 2310, 2314, 2315, 2316, 2317, 2318, 2323, 2364, 2365)  # <<< NEW: the 29 KSNDMC stations (same list as in your other notebooks)

JOBS = []                                                                                 # <<< NEW: list of stations to process, each with its input and output files
for tc in trgcode:                                                                        # <<< NEW: loop over the KSNDMC stations
    JOBS.append({'name': 'yp' + str(tc),                                                  # <<< NEW: station label
                 'complete': TABLE_DIR + 'yp' + str(tc) + ' MATLAB.xlsx',                 # <<< NEW: gap-free days (file name taken from your "Empty cells" and "Creating 2hr" notebooks)
                 'gaps': TABLE_DIR + 'yp' + str(tc) + ' NAN.xlsx',                        # <<< NEW: days to be filled (file name from "Empty cells" notebook)
                 'gaps_out': OUT_DIR + 'yp' + str(tc) + ' missing_nonrainy.xlsx',         # <<< CHANGED: copy of the days kept for filling, now saved in OUT_DIR (01_KNN_gap_filling)
                 'out': OUT_DIR + 'yp' + str(tc) + ' fill_python.xlsx'})                  # <<< CHANGED: filled hourly values, now saved in OUT_DIR (01_KNN_gap_filling); the old "yp... fill.xlsx" files in the table folder stay untouched
JOBS.append({'name': 'imd5',                                                              # IMD station 5, the only station run in the notebook
             'complete': IMD_DIR + 'imd5 MATLAB.xlsx',                                    # <<< CHANGED: gap-free days (path changed to E:)
             'gaps': IMD_DIR + 'imd5 NAN.xlsx',                                           # <<< CHANGED: days to be filled (path changed to E:)
             'gaps_out': OUT_DIR + 'imd5_missing_nonrainy.xlsx',                          # <<< CHANGED: copy of the days kept for filling, now saved in OUT_DIR (01_KNN_gap_filling)
             'out': OUT_DIR + 'imd5_filled_python.xlsx'})                                 # <<< CHANGED: filled hourly values, now saved in OUT_DIR (01_KNN_gap_filling)
JOBS.append({'name': 'imd6',                                                              # <<< NEW: IMD station 6 (second IMD station), same file layout as IMD station 5
             'complete': IMD_DIR + 'imd6 MATLAB.xlsx',                                    # <<< NEW: gap-free days of IMD station 6
             'gaps': IMD_DIR + 'imd6 NAN.xlsx',                                           # <<< NEW: days to be filled of IMD station 6
             'gaps_out': OUT_DIR + 'imd6_missing_nonrainy.xlsx',                          # <<< NEW: copy of the days kept for filling, saved in OUT_DIR (01_KNN_gap_filling)
             'out': OUT_DIR + 'imd6_filled_python.xlsx'})                                 # <<< NEW: filled hourly values, saved in OUT_DIR (01_KNN_gap_filling)

# %% 3. FUNCTIONS --------------------------------------------------------------------------------------------
def get_neighbours(targets, pool_cf, k):                                                  # <<< NEW: finds the k nearest days for every target day (manuscript steps 1-2)
    nbrs = np.zeros((len(targets), k), dtype=int)                                         # <<< NEW: table: one row per target day, k neighbour positions per row
    for z in range(len(targets)):                                                         # <<< NEW: loop over target days
        d = (pool_cf - targets[z]) ** 2                                                   # <<< CHANGED: squared difference between target daily rainfall and every pool day (same formula as the notebook, now one vectorised line)
        nbrs[z] = np.argsort(d, kind='stable')[:k]                                        # <<< CHANGED: sort distances ascending and keep the first k neighbours (notebook kept only the 1st and k-th)
    return nbrs                                                                           # <<< NEW: give back the neighbour table


def reconstruct(targets, nbrs, pool_hr, cum_w, k, rng):                                   # <<< NEW: builds hourly values for every target day (manuscript steps 3-8)
    out = np.zeros((len(targets), 24))                                                    # <<< NEW: empty table for the 24 hourly values of each target day
    for z in range(len(targets)):                                                         # loop over target days (the notebook also looped over days)
        p1 = min(np.searchsorted(cum_w, rng.random()), k - 1)                             # <<< CHANGED: step 4 - random number U(0,1) picks neighbour p with probability w_m (the notebook always took the nearest one)
        p2 = min(np.searchsorted(cum_w, rng.random()), k - 1)                             # <<< CHANGED: step 5 - second random draw picks the second neighbour p* (the notebook took the k-th one)
        x_p = pool_hr[nbrs[z, p1]]                                                        # <<< CHANGED: hourly series of neighbour p
        x_ps = pool_hr[nbrs[z, p2]]                                                       # <<< CHANGED: hourly series of neighbour p*
        eps = rng.random(24)                                                              # <<< CHANGED: 24 NEW random numbers for this day (the notebook drew them once for all days)
        x_t = np.where(eps < PC, x_ps, x_p)                                               # step 6, Eq. (3): take the p* value where eps < Pc, otherwise the p value (crossover)
        eps2 = rng.random(24)                                                             # <<< CHANGED: separate random numbers for the mutation test (the notebook reused eps)
        x_star = np.where(eps2 < PM, x_t * PM + x_t, x_t)                                 # <<< CHANGED: step 7, Eq. (4) of the manuscript: x*Pm + x where eps < Pm (notebook used x*eps + x)
        s = x_star.sum()                                                                  # sum of the 24 hourly values
        if s > 0:                                                                         # if the day has some rain
            out[z] = x_star * targets[z] / s                                              # step 8, Eq. (5): rescale so the 24 hours add up to the target daily rainfall
        else:                                                                             # if the neighbour days were all dry
            out[z] = x_star                                                               # keep the values as they are (as in the notebook)
    return out                                                                            # <<< NEW: give back the hourly table


def nse_hourly(aj, obs, target):                                                          # <<< NEW: hourly NSE written as a function (same formula as the notebook)
    diff = np.sum((aj - obs) ** 2)                                                        # sum of squared errors between reconstructed and observed hourly values
    ref = target / 24.0                                                                   # benchmark: the daily total spread equally over 24 hours (as in the notebook)
    diff_mean = np.sum((obs - ref[:, None]) ** 2)                                         # sum of squared errors of that benchmark
    return 1 - diff / diff_mean, diff, diff_mean                                          # NSE = 1 - error / benchmark error


def nse_daily(aj, obs_daily):                                                             # <<< NEW: daily NSE written as a function (same formula as the notebook)
    aj_daily = aj.sum(axis=1)                                                             # daily total from the reconstructed hourly values
    diff1 = np.sum((aj_daily - obs_daily) ** 2)                                           # sum of squared errors of the daily totals
    mj = obs_daily.mean()                                                                 # mean observed daily rainfall
    diff_mean1 = np.sum((obs_daily - mj) ** 2)                                            # <<< CHANGED: standard NSE denominator, spread of the OBSERVED daily totals around their mean (the notebook used the reconstructed totals)
    return 1 - diff1 / diff_mean1, diff1, diff_mean1                                      # NSE = 1 - error / denominator


def peak_check(aj, obs):                                                                  # <<< NEW: checks the hourly peaks (the values that become the 1-hour annual maxima)
    pk_rec = aj.max(axis=1)                                                               # <<< NEW: highest reconstructed hourly value of every test day
    pk_obs = obs.max(axis=1)                                                              # <<< NEW: highest observed hourly value of the same test day
    pk_nse = 1 - np.sum((pk_rec - pk_obs) ** 2) / np.sum((pk_obs - pk_obs.mean()) ** 2)  # <<< NEW: NSE of the daily peak (reconstructed vs observed), standard form
    pk_bias = pk_rec.mean() / pk_obs.mean()                                               # <<< NEW: mean reconstructed peak divided by mean observed peak (1 = no bias, below 1 = peaks too low)
    return pk_nse, pk_bias                                                                # <<< NEW: give back both numbers


def run_station(job):                                                                     # <<< NEW: runs the whole notebook procedure for one station
    # ---- importing data for training and filling ---------------------------------------------------------
    raw_data = pd.read_excel(job['complete'])                                             # importing the available (gap-free) data
    index_CF = raw_data[(raw_data['CF'] == 0)].index                                      # identifying non-rainy days
    raw_data.drop(index_CF, inplace=True)                                                 # drop non-rainy days (kept as in the notebook)
    data1 = raw_data.drop(['Date'], axis=1)                                               # remove the Date column
    fill_data = pd.read_excel(job['gaps'])                                                # importing the data to be filled
    if 'Date' not in fill_data.columns:                                                   # <<< NEW: the KSNDMC "NAN" files store the date in a column called 'Unnamed: 0', not 'Date'
        fill_data = fill_data.rename(columns={'Unnamed: 0': 'Date'})                      # <<< NEW: rename it to 'Date' so the rest of the code works for every station
    if 'daily IMD' not in fill_data.columns:                                              # <<< NEW: the file of station yp2308 names this column 'IMD daily' instead of 'daily IMD'
        fill_data = fill_data.rename(columns={'IMD daily': 'daily IMD'})                  # <<< NEW: rename it so every station uses the same column name
    index_IMD = fill_data[(fill_data['daily IMD'] == 0)].index                           # identifying non-rainy days
    fill_data.drop(index_IMD, inplace=True)                                               # drop non-rainy days (kept as in the notebook)
    fill_dates = fill_data['Date'].reset_index(drop=True)                                 # <<< NEW: remember the dates of the days to be filled, needed for the output file
    data2 = fill_data.drop(['Date'], axis=1)                                              # remove the Date column

    k = round(sqrt(len(raw_data)))                                                        # number of neighbours = square root of the number of available days
    m = np.arange(1, k + 1)                                                               # <<< NEW: neighbour ranks 1, 2, ..., k
    w = (1.0 / m) / np.sum(1.0 / m)                                                       # <<< NEW: step 3, Eq. (2): w_m = (1/m) / sum(1/j); closer neighbours get higher weight
    cum_w = np.cumsum(w)                                                                  # <<< NEW: cumulative weights, used to turn a random number into a neighbour

    # ---- obtaining training and testing sets by the split ratio 0.8 --------------------------------------
    x = round(len(data1) * SPLIT_RATIO)                                                   # 80 % of the data is used for training
    y = [i for i in data1.index]                                                          # all row labels of the gap-free data
    rng_split = np.random.default_rng(SPLIT_SEED)                                         # <<< NEW: seeded generator so the split can be repeated
    train_index = rng_split.choice(y, size=x, replace=False)                              # <<< CHANGED: random labels without replacement (notebook used random.sample)
    test_index = np.setdiff1d(y, train_index)                                             # labels not in the training set form the testing set

    cols = HOUR_COLS + ['daily', 'daily IMD', 'CF']                                       # <<< CHANGED: column list built from HOUR_COLS (same columns as the notebook)
    train_set = pd.DataFrame(data1, columns=cols, index=train_index)                      # training table
    test_set = pd.DataFrame(data1, columns=cols, index=test_index)                        # testing table

    train_cf = train_set['CF'].to_numpy()                                                 # <<< NEW: daily totals of the training days as an array
    train_hr = train_set[HOUR_COLS].to_numpy()                                            # <<< NEW: hourly values of the training days as an array
    test_target = test_set['CF'].to_numpy()                                               # <<< CHANGED: target daily rainfall of the testing days (notebook: test_set['CF'][z])
    test_hr = test_set[HOUR_COLS].to_numpy()                                              # <<< NEW: observed hourly values of the testing days
    test_daily = test_set['daily'].to_numpy()                                             # <<< NEW: observed daily totals of the testing days

    # ---- training and testing the KNN algorithm: try N_RESAMPLES random sequences -------------------------
    nbrs_test = get_neighbours(test_target, train_cf, k)                                  # <<< NEW: neighbours of every testing day (they do not change between random sequences)
    best_nse = -np.inf                                                                    # <<< NEW: best hourly NSE found so far
    best_seed = BASE_SEED                                                                 # <<< NEW: seed of the best random sequence
    best_daily = np.nan                                                                   # <<< NEW: daily NSE of the best random sequence
    best_pk_nse = np.nan                                                                  # <<< NEW: peak NSE of the best random sequence
    best_pk_bias = np.nan                                                                 # <<< NEW: peak bias of the best random sequence
    for r in range(N_RESAMPLES):                                                          # <<< NEW: loop over random sequences (manuscript: "random resampling sequence that yielded minimum NSE error")
        seed = BASE_SEED + r                                                              # <<< NEW: seed of this sequence
        rng = np.random.default_rng(seed)                                                 # <<< NEW: random generator for this sequence
        aj = reconstruct(test_target, nbrs_test, train_hr, cum_w, k, rng)                 # <<< CHANGED: hourly values for the testing days
        nse_h, diff, diff_mean = nse_hourly(aj, test_hr, test_target)                     # hourly NSE of this sequence
        nse_d, diff1, diff_mean1 = nse_daily(aj, test_daily)                              # daily NSE of this sequence
        pk_nse, pk_bias = peak_check(aj, test_hr)                                         # <<< NEW: hourly-peak check of this sequence
        if nse_h > best_nse:                                                              # <<< NEW: highest NSE = minimum NSE error
            best_nse = nse_h                                                              # <<< NEW: store the best hourly NSE
            best_seed = seed                                                              # <<< NEW: store the seed of that sequence
            best_daily = nse_d                                                            # <<< NEW: store the daily NSE of that sequence
            best_pk_nse = pk_nse                                                          # <<< NEW: store the peak NSE of that sequence
            best_pk_bias = pk_bias                                                        # <<< NEW: store the peak bias of that sequence
    print(job['name'], 'k =', k, 'best seed =', best_seed, 'hourly NSE =', best_nse, 'daily NSE =', best_daily, 'peak NSE =', best_pk_nse, 'peak bias =', best_pk_bias)  # <<< CHANGED: print the result (notebook printed eps, errors and NSE); peak NSE and peak bias added

    # ---- filling the gaps with the best random sequence ----------------------------------------------------
    fill_target = data2['daily IMD'].to_numpy()                                           # <<< CHANGED: target daily rainfall of the days to be filled (IMD interpolated)
    pool_cf = data1['CF'].to_numpy()                                                      # <<< NEW: daily totals of ALL gap-free days (the pool used for filling)
    pool_hr = data1[HOUR_COLS].to_numpy()                                                 # <<< NEW: hourly values of ALL gap-free days
    nbrs_fill = get_neighbours(fill_target, pool_cf, k)                                   # <<< NEW: neighbours of every day to be filled
    rng = np.random.default_rng(best_seed)                                                # <<< NEW: generator with the best seed
    filled = reconstruct(fill_target, nbrs_fill, pool_hr, cum_w, k, rng)                  # <<< CHANGED: hourly values of the days to be filled (the notebook wrote into the test-sized table and stopped with IndexError)

    out = pd.DataFrame(filled, columns=HOUR_COLS)                                         # <<< CHANGED: filled values as a table (new table sized to the days to be filled)
    out['daily'] = filled.sum(axis=1)                                                     # <<< CHANGED: daily total column (equals the target when the day had rain)
    out.insert(0, 'Date', fill_dates)                                                     # <<< NEW: Date column first, because "Creating 2hr, 6hr, 12hr, 24hr data" sets the index from 'Date'
    fill_data.to_excel(job['gaps_out'])                                                   # save the days kept for filling (as in the notebook)
    out.to_excel(job['out'], index=False)                                                 # <<< CHANGED: save the filled hourly values (index=False so no extra column appears)
    return {'station': job['name'], 'k': k, 'best_seed': best_seed,                       # <<< NEW: summary row for this station
            'hourly_NSE': best_nse, 'daily_NSE': best_daily,                              # <<< NEW: NSE values of the best sequence
            'peak_NSE': best_pk_nse, 'peak_bias': best_pk_bias,                           # <<< NEW: hourly-peak check of the best sequence
            'n_test_days': len(test_target), 'n_filled_days': len(filled)}                # <<< NEW: sizes of the test set and of the filled set


# %% 4. RUN ALL STATIONS (executes only when YOU run this cell) -----------------------------------------------
summary = []                                                                              # <<< NEW: list that collects one summary row per station
for job in JOBS:                                                                          # <<< NEW: loop over all stations
    summary.append(run_station(job))                                                      # <<< NEW: process one station and store its summary
summary = pd.DataFrame(summary)                                                           # <<< NEW: summary rows as a table
os.makedirs(OUT_DIR, exist_ok=True)                                                       # <<< NEW: create the output folder if it does not exist yet (it did not when checked)
summary.to_excel(OUT_DIR + 'KNN_NSE_summary.xlsx', index=False)                           # <<< NEW: save the NSE of every station (the manuscript can report these)
print(summary)                                                                            # <<< NEW: show the table in the console
