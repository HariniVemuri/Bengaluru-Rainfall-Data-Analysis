# -*- coding: utf-8 -*-                                                                   # file encoding line (Spyder default header)
"""
STEP 7: scaling test (non-central moments, scaling lines, scaling exponent) for every station.

Based on: E:/MTech_project/Miniproject/Scale Invariance method.ipynb  (cell 2 for the moments and the plots,
          and the Beta files Beta_KSNDMC.xlsx / Beta values_IMD.xlsx for the scaling exponent)
The formulas, the order of the calculation and the plot layout are those of the notebook.

WHAT IT DOES FOR EACH STATION
  1. Reads the refitted GEV parameters (Shape, Location, Scale) of the 10 durations
     from Computations/05_Univariate_GEV_MLE/{station} parameters.xlsx
  2. Calculates the first three non-central moments NCM1, NCM2, NCM3 of every duration (notebook formulas)
     and divides them by duration**order (NCM_t, the table the notebook plots)
  3. Fits a straight line to log10(NCM_t) against log10(duration) for each moment (np.polyfit, as in the notebook)
     and plots the three lines with their equations (as in the notebook)
  4. Scaling exponent: the notebook files Beta_KSNDMC.xlsx and Beta values_IMD.xlsx hold the three slopes
     (NCM1, NCM2, NCM3) and a fourth value called NCM. I checked these files: NCM is the slope of the straight line
     through the three slopes plotted against the moment order 1, 2, 3 (for example yp99:
     (-2.4640 - (-0.8147)) / 2 = -0.8246). The code does exactly that.
     If the process is simple scaling, the three slopes are proportional to the moment order.

OUTPUT (Computations/06_Scaling_test/)
  - {station} NCM.xlsx, {station} NCM_t.xlsx   moments and moments / duration**order (as in the notebook)
  - {station} NCMvsTime.png                    the plot of the notebook (saved at dpi = 600)
  - Beta_all_stations.xlsx                     the slopes and the scaling exponent of all stations
                                               (the table you built by hand as Beta_KSNDMC.xlsx / Beta values_IMD.xlsx)

ADDED AT YOUR REQUEST
  - Dots at every duration on the NCM plot.
  - QQ comparison as in Chandra et al. (2015): for durations 2-24 h, the sorted observed annual maxima are plotted
    against the GEV quantiles (same probabilities, i/(n+1)) obtained by scaling the 1-hour GEV fit to that duration:
    location and scale are multiplied by duration**Beta_depth, the shape is kept (manuscript Eqs. 9-11).
    Beta_depth = 1 - |NCM|, because the moments of the notebook are depth / duration**order.
    NOTE: this is NOT the exponent the old code applies (the old code multiplies depth parameters by j**|NCM|).
    Using |NCM| = 0.85 on depth would multiply 1-hour values by 24**0.85 = 14.9 at 24 h, while the observed 24-hour
    values are only about 1.6-1.9 times the 1-hour values.
  - New columns of Beta_all_stations.xlsx: Beta_depth and R2_QQ. Output plot: {station} QQ_scaling.png (dpi = 600).

SAME AS THE NOTEBOOK, KEPT ON PURPOSE
  - KSNDMC stations use abs(shape) in the moment formulas (notebook cell 2); IMD stations do not (notebook cell 7).

HOW TO READ THIS FILE
  - Every line carries a comment.
  - "# <<< CHANGED" = line differs from the notebook;  "# <<< NEW" = line that did not exist in the notebook.
  - Search for  <<<  in Spyder (Ctrl+F) to jump through every change.

NOT RUN. The script only writes files when YOU run it.
"""

# %% 1. IMPORTS ----------------------------------------------------------------------------------------------
import os                                                                                 # <<< NEW: creating the output folder
import math                                                                               # gamma function (same import as the notebook)
import numpy as np                                                                        # arrays and the straight-line fits
import pandas as pd                                                                       # tables and Excel files
import matplotlib.pyplot as plt                                                           # plots
from scipy.stats import genextreme as gev                                                 # <<< NEW: GEV quantile function, used in the QQ comparison

# %% 2. SETTINGS ---------------------------------------------------------------------------------------------
BASE = "E:/MTech_project/MTech_Results/Final_plots/Paper/Theoritical and Applied Climatology/Computations/"  # <<< CHANGED: folder of all results (the notebook used D:/IISC notes/...)
IN05 = BASE + "05_Univariate_GEV_MLE/"                                                    # <<< CHANGED: folder of the refitted GEV parameters (the notebook fitted inside the same loop)
OUT06 = BASE + "06_Scaling_test/"                                                         # <<< CHANGED: folder for the results of this step
IN03 = BASE + "03_Rolling_annual_maxima/"                                                 # <<< NEW: folder of the annual maxima, needed for the QQ comparison
QQ_DURS = (1, 3, 6, 12, 24)                                                               # <<< NEW: durations (hours) of the separate QQ plots, one panel per duration
k = (1, 2, 3, 6, 9, 12, 15, 18, 21, 24)                                                   # durations in hours (the KSNDMC list of the notebook; used for IMD stations too, because 2 h now exists for them)

trgcode = (99, 680, 684, 801, 890, 1018, 1024, 1031, 1035, 1050, 2300, 2301, 2302, 2303, 2304, 2305,
           2306, 2307, 2308, 2309, 2310, 2314, 2315, 2316, 2317, 2318, 2323, 2364, 2365)  # the 29 KSNDMC stations (same list as the notebook)
JOBS = []                                                                                 # <<< NEW: list of (file prefix, plot title, use abs(shape))
for tc in trgcode:                                                                        # <<< NEW: loop over the KSNDMC stations
    JOBS.append(('yp' + str(tc), 'KSNDMC station %d' % tc, True))                         # <<< NEW: title as in the notebook; abs(shape) is used, as in notebook cell 2
JOBS.append(('imd5', 'IMD station 43295', False))                                         # <<< NEW: IMD station 5 (title as in notebook cell 7); abs(shape) is NOT used, as in notebook cell 7
JOBS.append(('imd6', 'IMD station 43296', False))                                         # <<< NEW: IMD station 6; abs(shape) is NOT used, as in notebook cell 7

# %% 3. MOMENTS, SCALING LINES, SCALING EXPONENT -----------------------------------------------------------------
os.makedirs(OUT06, exist_ok=True)                                                         # <<< NEW: create the output folder if needed
beta_rows = []                                                                            # <<< NEW: one row per station for the combined Beta table
for st, title, use_abs in JOBS:                                                           # loop over stations (the notebook looped over trgcode)
    par = pd.read_excel(IN05 + st + ' parameters.xlsx', index_col='Hour')                 # <<< CHANGED: GEV parameters of this station, one row per duration
    df1 = pd.DataFrame(0.0, columns=['NCM1', 'NCM2', 'NCM3'], index=k)                    # non-central moments of every duration (same as the notebook)
    df2 = pd.DataFrame(0.0, columns=['NCM1', 'NCM2', 'NCM3'], index=k)                    # moments divided by duration**order (same as the notebook)
    for i in k:                                                                           # loop over durations
        shape = par.loc[i, 'Shape']                                                       # <<< CHANGED: shape of this duration (read from the parameters table)
        loc = par.loc[i, 'Location']                                                      # <<< CHANGED: location of this duration
        scale = par.loc[i, 'Scale']                                                       # <<< CHANGED: scale of this duration
        if use_abs:                                                                       # <<< NEW: KSNDMC stations take the absolute value of the shape
            shape = abs(shape)                                                            # same as notebook cell 2: shape = abs(shape)
        df1.loc[i, 'NCM1'] = pow((loc + (scale / shape)), 1) + pow(-1, 1) * pow((scale / shape), 1) * math.gamma(1 + shape * 1)  # first moment (notebook formula)
        df2.loc[i, 'NCM1'] = (df1.loc[i, 'NCM1']) / i                                     # first moment / duration
        df1.loc[i, 'NCM2'] = (pow((loc + (scale / shape)), 2) + pow(-1, 2) * pow((scale / shape), 2) * math.gamma(1 + shape * 2)
                              + 2 * sum(pow(-1, x) * pow((scale / shape), x) * pow((loc + (scale / shape)), 2 - x) * math.gamma(1 + x * shape) for x in [1]))  # second moment (notebook formula)
        df2.loc[i, 'NCM2'] = (df1.loc[i, 'NCM2']) / (pow(i, 2))                           # second moment / duration**2
        df1.loc[i, 'NCM3'] = (pow((loc + (scale / shape)), 3) + pow(-1, 3) * pow((scale / shape), 3) * math.gamma(1 + shape * 3)
                              + 3 * sum(pow(-1, x) * pow((scale / shape), x) * pow((loc + (scale / shape)), 3 - x) * math.gamma(1 + x * shape) for x in [1, 2]))  # third moment (notebook formula)
        df2.loc[i, 'NCM3'] = (df1.loc[i, 'NCM3']) / (pow(i, 3))                           # third moment / duration**3

    df1.to_excel(OUT06 + st + ' NCM.xlsx')                                                # <<< CHANGED: save the moments (notebook: "yp.. NCM.xlsx")
    df2.to_excel(OUT06 + st + ' NCM_t.xlsx')                                              # <<< CHANGED: save moments / duration**order (notebook: "yp.. NCM_t.xlsx")

    fig, ax1 = plt.subplots()                                                             # figure of the notebook
    z = np.polyfit(np.log10(df2.index), np.log10(df2['NCM1']), 1)                         # straight line through log10(NCM1/duration) against log10(duration)
    p = np.poly1d(z)                                                                      # that line as a function
    plt.plot(np.log10(df2.index), p(np.log10(df2.index)), "w")                            # the notebook draws the fitted line in white (invisible on a white background)
    y = np.polyfit(np.log10(df2.index), np.log10(df2['NCM2']), 1)                         # same for the second moment
    q = np.poly1d(y)                                                                      # that line as a function
    plt.plot(np.log10(df2.index), q(np.log10(df2.index)), "w")                            # white line, as in the notebook
    u = np.polyfit(np.log10(df2.index), np.log10(df2['NCM3']), 1)                         # same for the third moment
    r = np.poly1d(u)                                                                      # that line as a function
    plt.plot(np.log10(df2.index), r(np.log10(df2.index)), "w")                            # white line, as in the notebook
    ax1.plot(np.log10(df2.index), np.log10(df2['NCM1']), marker='o', label='NCM1')        # <<< CHANGED: the first moment, now with a dot at every duration
    ax1.plot(np.log10(df2.index), np.log10(df2['NCM2']), marker='o', label='NCM2')        # <<< CHANGED: the second moment, now with a dot at every duration
    ax1.plot(np.log10(df2.index), np.log10(df2['NCM3']), marker='o', label='NCM3')        # <<< CHANGED: the third moment, now with a dot at every duration
    ax1.legend()                                                                          # legend
    plt.xlabel('Time (hrs)')                                                              # x label (as in the notebook)
    plt.ylabel('NCM')                                                                     # y label (as in the notebook)
    plt.title(title)                                                                      # title (as in the notebook)
    plt.text(1.5, 0.5, "y=%.2fx+%.2f" % (z[0], z[1]), ha="right")                         # <<< CHANGED: equation of the first line with 2 decimals (the notebook printed 6 decimals)
    plt.text(1.5, 1, "y=%.2fx+%.2f" % (y[0], y[1]), ha="right")                           # <<< CHANGED: equation of the second line with 2 decimals
    plt.text(1.5, 2, "y=%.2fx+%.2f" % (u[0], u[1]), ha="right")                           # <<< CHANGED: equation of the third line with 2 decimals
    plt.savefig(OUT06 + st + ' NCMvsTime.png', dpi=600)                                   # <<< CHANGED: save the plot at dpi = 600 (notebook used the default dpi)
    plt.close(fig)                                                                        # <<< NEW: close the figure so 31 plots do not stay open

    slopes = [z[0], y[0], u[0]]                                                           # <<< NEW: the three slopes (what the notebook printed on the plot and you copied into the Beta file)
    order = [1, 2, 3]                                                                     # <<< NEW: moment orders
    line = np.polyfit(order, slopes, 1)                                                   # <<< NEW: straight line through the slopes against the moment order (checked against Beta_KSNDMC.xlsx and Beta values_IMD.xlsx)
    # ---- QQ comparison (as in Chandra et al. 2015): observed quantiles against quantiles estimated with scaling, durations 2-24 h ----
    b_exp = abs(line[0])                                                                  # <<< NEW: size of the scaling exponent (the "NCM" value without its sign, as the old code takes abs(Beta['NCM']))
    beta_depth = 1 - b_exp                                                                # <<< NEW: exponent for the DEPTH parameters. The moments above are depth / duration**order, so their slope equals (depth exponent - 1) times the order; the depth exponent is therefore 1 - |slope|
    c1 = par.loc[1, 'Shape']                                                              # <<< NEW: shape of the 1-hour fit (scipy c with its sign); simple scaling keeps the shape unchanged
    l1 = par.loc[1, 'Location']                                                           # <<< NEW: location of the 1-hour fit (mm)
    s1 = par.loc[1, 'Scale']                                                              # <<< NEW: scale of the 1-hour fit (mm)
    obs_q = []                                                                            # <<< NEW: observed quantiles of all durations
    est_q = []                                                                            # <<< NEW: quantiles estimated by scaling the 1-hour fit, same probabilities
    for d in k[1:]:                                                                       # <<< NEW: durations 2 to 24 hours (1 hour is the reference and would fit perfectly)
        x = np.sort(pd.read_excel(IN03 + str(d) + 'hr/' + st + '_' + str(d) + 'hrmax.xlsx')['RAINFALL'].dropna().to_numpy())  # <<< NEW: observed annual maxima of this duration, sorted
        pp = np.arange(1, len(x) + 1) / (len(x) + 1)                                      # <<< NEW: non-exceedance probability of each sorted value (Weibull plotting position i/(n+1))
        est = gev.ppf(pp, c1, loc=l1 * d ** beta_depth, scale=s1 * d ** beta_depth)       # <<< NEW: GEV quantiles at the same probabilities, from the 1-hour parameters scaled to duration d (location and scale multiplied by d**beta_depth)
        obs_q.extend(x)                                                                   # <<< NEW: collect the observed quantiles
        est_q.extend(est)                                                                 # <<< NEW: collect the estimated quantiles
    obs_q = np.array(obs_q)                                                               # <<< NEW: observed quantiles as an array
    est_q = np.array(est_q)                                                               # <<< NEW: estimated quantiles as an array
    r2_qq = np.corrcoef(obs_q, est_q)[0, 1] ** 2                                          # <<< NEW: R-square of the QQ plot (squared correlation of the points)
    fig2, ax2 = plt.subplots(figsize=(5, 5))                                              # <<< NEW: figure of the QQ plot
    ax2.scatter(est_q, obs_q, s=6)                                                        # <<< NEW: one dot per duration and sorted year
    lim = max(obs_q.max(), est_q.max())                                                   # <<< NEW: upper limit of both axes
    ax2.plot([0, lim], [0, lim], 'k-', lw=0.8)                                            # <<< NEW: 1:1 line
    ax2.set_xlabel('Quantiles estimated with scaling (mm)')                               # <<< NEW: x label
    ax2.set_ylabel('Observed quantiles (mm)')                                             # <<< NEW: y label
    ax2.set_title(title)                                                                  # <<< NEW: title
    ax2.text(0.05, 0.92, 'R2 = %.2f' % r2_qq, transform=ax2.transAxes)                   # <<< NEW: R-square written on the plot
    fig2.savefig(OUT06 + st + ' QQ_scaling.png', dpi=600, bbox_inches='tight')            # <<< NEW: save the QQ plot at dpi = 600
    plt.close(fig2)                                                                       # <<< NEW: close the figure
    # ---- QQ plots of single durations (1, 3, 6, 12, 24 h), one figure with five panels per station ----
    fig3, axs = plt.subplots(1, len(QQ_DURS), figsize=(3.2 * len(QQ_DURS), 3.4))          # <<< NEW: one panel per duration
    for ax3, d in zip(axs, QQ_DURS):                                                      # <<< NEW: loop over the panels and durations
        x = np.sort(pd.read_excel(IN03 + str(d) + 'hr/' + st + '_' + str(d) + 'hrmax.xlsx')['RAINFALL'].dropna().to_numpy())  # <<< NEW: observed annual maxima of this duration, sorted
        pp = np.arange(1, len(x) + 1) / (len(x) + 1)                                      # <<< NEW: non-exceedance probability of each sorted value (i/(n+1))
        est = gev.ppf(pp, c1, loc=l1 * d ** beta_depth, scale=s1 * d ** beta_depth)       # <<< NEW: GEV quantiles from the 1-hour fit scaled to this duration (for 1 h the factor is 1, so this is the 1-hour fit itself)
        r2_d = np.corrcoef(x, est)[0, 1] ** 2                                             # <<< NEW: R-square of this duration
        ax3.scatter(est, x, s=8)                                                          # <<< NEW: one dot per sorted year
        lim3 = max(x.max(), est.max())                                                    # <<< NEW: upper limit of both axes of this panel
        ax3.plot([0, lim3], [0, lim3], 'k-', lw=0.8)                                      # <<< NEW: 1:1 line
        ax3.set_title(str(d) + ' h')                                                      # <<< NEW: duration of this panel
        ax3.text(0.05, 0.88, 'R2 = %.2f' % r2_d, transform=ax3.transAxes)                 # <<< NEW: R-square written in the panel
        ax3.set_xlabel('Estimated (mm)')                                                  # <<< NEW: x label
    axs[0].set_ylabel('Observed (mm)')                                                    # <<< NEW: y label of the first panel
    fig3.suptitle(title)                                                                  # <<< NEW: station title
    fig3.tight_layout()                                                                   # <<< NEW: arrange the panels
    fig3.savefig(OUT06 + st + ' QQ_by_duration.png', dpi=600, bbox_inches='tight')        # <<< NEW: save at dpi = 600
    plt.close(fig3)                                                                       # <<< NEW: close the figure
    beta_rows.append({'Station': st, 'NCM1': z[0], 'NCM2': y[0], 'NCM3': u[0],            # <<< NEW: slopes of the three moments (same names as in Beta_KSNDMC.xlsx)
                      'NCM': line[0],                                                     # <<< NEW: slope of the line through the three slopes = the scaling exponent value stored in the "NCM" column of Beta_KSNDMC.xlsx
                      'Intercept': line[1],                                               # <<< NEW: intercept of that line (zero for exact simple scaling)
                      'R2': np.corrcoef(order, slopes)[0, 1] ** 2,                        # <<< NEW: how close the three slopes are to a straight line
                      'Beta_depth': beta_depth,                                           # <<< NEW: exponent applied to the depth parameters in the QQ comparison (1 - |NCM|)
                      'R2_QQ': r2_qq})                                                    # <<< NEW: R-square of the QQ comparison
    print(st, 'done')                                                                     # <<< NEW: progress message

pd.DataFrame(beta_rows).to_excel(OUT06 + 'Beta_all_stations.xlsx', index=False)           # <<< NEW: save the slopes and the scaling exponent of all stations
print(pd.DataFrame(beta_rows))                                                            # <<< NEW: show the table in the console
