# Copy of r37_diagnosis_figure_64.py with all text raised to >= 7 pt (2026-12-24).
"""R37: manuscript Fig. 3 (64-gauge error diagnosis). Reads r25 (D1-D3), r33 (P1 pentad) and r30 (setting) CSVs only; labels only trans-Himalayan gauges.
Usage: python -I r37_diagnosis_figure_64.py <expanded_eval_folder> <new_output_folder>"""
import sys, os
sys.dont_write_bytecode = True
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib.patheffects as pe
IN, OUT = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]); os.makedirs(OUT, exist_ok=False)
plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'axes.linewidth': 0.6, 'savefig.dpi': 600, 'pdf.fonttype': 42})
_S = pd.read_csv(IN + r'\r30_gradient\station_mean_annual_obs_vs_chirps.csv'); SET = _S[_S.in_primary].set_index('station_uid')['setting']
LEE = set(SET[SET.str.startswith('trans')].index); assert len(LEE) == 10 and len(SET) == 64
CW, CL = '#0072B2', '#E69F00'; st = lambda u: dict(marker='s', mfc=CL) if u in LEE else dict(marker='o', mfc=CW)
short = lambda n: n.replace(' (Muktinath)', '').replace('Ranipauwa', 'Muktinath')
OFF = {'Larke Samdo': (-3, 3), 'Lete': (-3, -7), 'Chhoser': (3, -9)}; HR = {'Larke Samdo', 'Lete'}
lab = lambda ax, x, y, n: ax.annotate(short(n), (x, y), xytext=OFF.get(n, (3, 2)), textcoords='offset points', ha='right' if n in HR else 'left', fontsize=7, path_effects=[pe.withStroke(linewidth=1.3, foreground='white')])
fig, ax = plt.subplots(2, 2, figsize=(7.09, 6.2)); (a, b), (c, d) = ax
# (a) D1
T1 = pd.read_csv(IN + r'\r25_diagnosis\D1_frequency_intensity_by_station.csv'); T1 = T1[(T1.threshold_mm == 1.0) & (T1.season == 'all')].set_index('station_uid').loc[SET.index]
for u, r in T1.iterrows():
    a.plot(np.exp(r.lnFR), np.exp(r.lnIR), ms=4, mec='k', mew=0.4, ls='', **st(u))
    if u in LEE: lab(a, np.exp(r.lnFR), np.exp(r.lnIR), r['name'])
a.set_xscale('log'); a.set_yscale('log'); xs = np.geomspace(0.9, 4, 50)
for R in (0.5, 1, 2):
    a.plot(xs, R / xs, color='0.55' if R == 1 else '0.8', lw=0.6, ls='-' if R == 1 else '--', zorder=0)
a.text(3.3, 1 / 3.3 * 1.05, 'equal totals', fontsize=7, color='0.4', ha='right', va='bottom', rotation=-33)
a.set_xlim(0.95, 3.6); a.set_ylim(0.28, 2.1); a.axvline(1, color='0.85', lw=0.5); a.axhline(1, color='0.85', lw=0.5)
a.set_xticks([1, 1.5, 2, 3]); a.set_xticklabels(['1', '1.5', '2', '3']); a.set_yticks([0.3, 0.5, 0.7, 1, 1.5, 2]); a.set_yticklabels(['0.3', '0.5', '0.7', '1', '1.5', '2']); a.minorticks_off()
a.set_xlabel('Wet-day frequency ratio, CHIRPS/gauge (≥1 mm)'); a.set_ylabel('Wet-day intensity ratio, CHIRPS/gauge')
# (b) daily vs pentad r
P = pd.read_csv(IN + r'\r33_robustness\P1_pentad_vs_daily_by_station.csv').set_index('station_uid').loc[SET.index]
for u, r in P.iterrows():
    b.plot(r.daily_r, r.pentad_r, ms=4, mec='k', mew=0.4, ls='', **st(u))
b.plot([0, 1], [0, 1], color='0.6', lw=0.6); b.set_xlim(0.1, 0.65); b.set_ylim(0.1, 0.9)
b.set_xlabel('Daily r'); b.set_ylabel('Pentad (5-day) r')
b.text(0.12, 0.86, f'median daily r = {P.daily_r.median():.2f}\nmedian pentad r = {P.pentad_r.median():.2f}', fontsize=7, va='top')
# (c) monthly MSE partition, stations sorted by anomaly-error share
T2 = pd.read_csv(IN + r'\r25_diagnosis\D2_mse_partition_and_LOYO_correction.csv').set_index('station_uid').loc[SET.index].sort_values('frac_residual_timing')
x = np.arange(len(T2)); bot = np.zeros(len(T2))
for col, cc, nm in (('frac_mean_bias', '#E69F00', 'Mean bias'), ('frac_seasonal_cycle', '#56B4E9', 'Seasonal cycle'), ('frac_residual_timing', '0.75', 'Month-to-month anomaly error')):
    c.bar(x, T2[col], bottom=bot, width=0.85, color=cc, label=nm, lw=0); bot += T2[col].values
for i, u in enumerate(T2.index):
    if u in LEE: c.plot(i, -0.025, marker='^', ms=3, mfc=CL, mec='k', mew=0.3, clip_on=False)
c.set_xlim(-0.8, len(T2) - 0.2); c.set_ylim(0, 1); c.set_xticks([]); c.set_xlabel('Gauges, sorted by anomaly-error share (▲ trans-Himalayan)', labelpad=8); c.set_ylabel('Fraction of monthly MSE')
c.legend(fontsize=7, frameon=True, framealpha=0.9, loc='upper right', edgecolor='none')
# (d) cold season vs monsoon
T3 = pd.read_csv(IN + r'\r25_diagnosis\D3_cold_vs_monsoon_by_station.csv').set_index('station_uid').loc[SET.index]
for u, r in T3.iterrows():
    d.plot(r.ratio_JJAS, r.ratio_cold, ms=4, mec='k', mew=0.4, ls='', **st(u))
    if u in LEE: lab(d, r.ratio_JJAS, r.ratio_cold, r['name'])
d.set_xscale('log'); d.set_yscale('log'); lim = (0.4, 4.2); d.plot(lim, lim, color='0.6', lw=0.6); d.set_xlim(lim); d.set_ylim(lim)
d.axvline(1, color='0.85', lw=0.5); d.axhline(1, color='0.85', lw=0.5)
for A in (d,):
    A.set_xticks([0.5, 1, 2, 3]); A.set_xticklabels(['0.5', '1', '2', '3']); A.set_yticks([0.5, 1, 2, 3]); A.set_yticklabels(['0.5', '1', '2', '3']); A.minorticks_off()
d.set_xlabel('Precipitation ratio CHIRPS/gauge, Jun–Sep'); d.set_ylabel('Precipitation ratio CHIRPS/gauge, Nov–Apr')
for k, A in enumerate((a, b, c, d)):
    A.set_title(f'({"abcd"[k]})', loc='left', fontsize=7.5, fontweight='bold'); A.spines[['top', 'right']].set_visible(False)
h = [plt.Line2D([], [], marker='o', ls='', ms=4, mfc=CW, mec='k', mew=0.4, label='Windward (54)'), plt.Line2D([], [], marker='s', ls='', ms=4, mfc=CL, mec='k', mew=0.4, label='Trans-Himalayan (10)')]
fig.legend(handles=h, loc='lower center', ncol=2, frameon=False, fontsize=7, bbox_to_anchor=(0.5, 0.0))
fig.tight_layout(h_pad=1.5, w_pad=1.5, rect=(0, 0.035, 1, 1)); fig.savefig(OUT + r'\Fig3_error_diagnosis_64.png'); fig.savefig(OUT + r'\Fig3_error_diagnosis_64.pdf'); print('ok')
