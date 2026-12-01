# -*- coding: utf-8 -*-                                                                   # file encoding line (Spyder default header)
"""
STEP 7 (presentation): one summary figure for the answer to Reviewer 1, comment 3 (simple scaling at every station).

  Panel (a)  the three log-log slopes (NCM1, NCM2, NCM3) of every station plotted against the moment order.
             Under simple scaling they fall on a straight line through the origin.
  Panel (b)  R-square against the 1:1 line of the disaggregation test of every station, sorted from the highest to
             the lowest: the 24-hour GEV is scaled to 1, 3, 6, 9, 12, 15, 18 and 21 h with the exponent 1 - |NCM|
             and its quantiles are compared with the observed annual maxima of those durations
             (column R2_1to1_1minus of the validation table, all durations pooled).

Input : Computations/06_Scaling_test/Beta_all_stations.xlsx   (written by 07_scaling_test.py)
        Computations/08_Validation/Disaggregation_validation_all_stations.xlsx   (written by 10_disaggregation_validation_from_24h.py)
Output: Computations/13_Figures/Fig_scaling_summary.png        (dpi = 600)
Nothing is recalculated; the script only reads and plots those numbers.

NEW SCRIPT. NOT RUN: it writes the figure only when YOU run it.
"""

# %% 1. IMPORTS ----------------------------------------------------------------------------------------------
import os                                                                                 # creating folders and setting environment variables
os.environ.setdefault('OMP_NUM_THREADS', '1')                                             # precaution against the earlier matplotlib / MKL crash on this machine
os.environ.setdefault('MKL_NUM_THREADS', '1')                                             # same precaution
os.environ.setdefault('KMP_DUPLICATE_LIB_OK', 'TRUE')                                     # same precaution
os.environ.setdefault('MKL_THREADING_LAYER', 'SEQUENTIAL')                                # same precaution
import numpy as np                                                                        # arrays
import pandas as pd                                                                       # reading the Excel table
import matplotlib.pyplot as plt                                                           # figure

# %% 2. SETTINGS ---------------------------------------------------------------------------------------------
BASE = "E:/MTech_project/MTech_Results/Final_plots/Paper/Theoritical and Applied Climatology/Computations/"  # folder of all results
XLS = BASE + "06_Scaling_test/Beta_all_stations.xlsx"                                     # table written by the scaling-test script
XLS2 = BASE + "08_Validation/Disaggregation_validation_all_stations.xlsx"                 # <<< NEW: table written by the disaggregation-validation script
OUT = BASE + "13_Figures/"                                                                # folder for manuscript figures
DPI = 600                                                                                 # resolution of the saved figure

# %% 3. READ THE TABLE ---------------------------------------------------------------------------------------
t = pd.read_excel(XLS)                                                                    # one row per station
val = pd.read_excel(XLS2)                                                                 # <<< NEW: validation results, one row per station
is_imd = t['Station'].str.startswith('imd')                                               # True for the two IMD stations
order = np.array([1, 2, 3])                                                               # moment orders

# %% 4. FIGURE -----------------------------------------------------------------------------------------------
fig, (axa, axb) = plt.subplots(1, 2, figsize=(11, 4.2), gridspec_kw={'width_ratios': [1, 1.7]})  # two panels side by side

# ---- panel (a): slope against moment order ----
for _, r in t[~is_imd].iterrows():                                                        # KSNDMC stations
    axa.plot(order, [r['NCM1'], r['NCM2'], r['NCM3']], color='0.6', lw=0.8, marker='o', ms=2.5)  # grey line with a dot at each order
for _, r in t[is_imd].iterrows():                                                         # IMD stations
    axa.plot(order, [r['NCM1'], r['NCM2'], r['NCM3']], lw=1.2, marker='o', ms=3.5, label=r['Station'])  # coloured line with a dot at each order
axa.plot([], [], color='0.6', lw=0.8, marker='o', ms=2.5, label='KSNDMC stations')        # empty line only to create one legend entry for the grey lines
mean_b = t['NCM'].mean()                                                                  # mean slope of the line through the three slopes (the scaling exponent value)
axa.plot([0, 3.2], [0, 3.2 * mean_b], 'k--', lw=1, label='Line through the origin (mean exponent)')  # reference line y = mean exponent x order
axa.set_xticks(order)                                                                     # ticks at the three moment orders
axa.set_xlabel('Moment order')                                                            # x label
axa.set_ylabel('Slope of log(NCM / duration$^{order}$) against log(duration)')            # y label
axa.legend(frameon=False, fontsize=7)                                                     # legend
axa.set_title('(a)', loc='left')                                                          # panel label

# ---- panel (b): R-square of the QQ comparison, sorted ----
s = val.sort_values('R2_1to1_1minus', ascending=False).reset_index(drop=True)             # <<< CHANGED: stations sorted from the highest to the lowest R-square of the disaggregation test (exponent 1 - |NCM|)
colors = ['tab:red' if v.startswith('imd') else '0.35' for v in s['Station']]             # IMD stations red, KSNDMC stations dark grey
axb.scatter(range(len(s)), s['R2_1to1_1minus'], c=colors, s=18)                           # <<< CHANGED: one dot per station
axb.set_xticks(range(len(s)))                                                             # one tick per station
axb.set_xticklabels([v.replace('yp', '') for v in s['Station']], rotation=90, fontsize=6)  # station names (yp prefix removed)
axb.set_ylabel('R$^2$ against the 1:1 line (24 h disaggregated to 1-21 h)')               # <<< CHANGED: y label
axb.set_xlabel('Station (KSNDMC number or imd5 / imd6)')                                  # x label
axb.set_title('(b)', loc='left')                                                          # panel label

fig.tight_layout()                                                                        # arrange the elements
os.makedirs(OUT, exist_ok=True)                                                           # create the figure folder if needed
fig.savefig(OUT + 'Fig_scaling_summary.png', dpi=DPI, bbox_inches='tight')                # save at dpi = 600
plt.show()                                                                                # show the figure in Spyder
