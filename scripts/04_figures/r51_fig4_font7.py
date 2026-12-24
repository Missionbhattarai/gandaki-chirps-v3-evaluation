# Copy of r41_rainshadow_figure.py with all text raised to >= 7 pt (2026-12-24).
"""R41: manuscript Fig. 4 (rain-shadow framing, user decision 2026-12-20). Reads r30 station table and r40 outputs only.
(a) gauge vs CHIRPS mean annual, windward-only RMA line; (b) CHIRPS/gauge ratio by setting with year- and station-resampled intervals of the medians.
Usage: python -I r41_rainshadow_figure.py <expanded_eval_folder> <new_output_folder>"""
import sys, os
sys.dont_write_bytecode = True
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib.patheffects as pe
IN, OUT = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]); os.makedirs(OUT, exist_ok=False)
plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'axes.linewidth': 0.6, 'savefig.dpi': 600, 'pdf.fonttype': 42})
S = pd.read_csv(IN + r'\r30_gradient\station_mean_annual_obs_vs_chirps.csv'); P = S[S.in_primary].copy(); assert len(P) == 64
P['lee'] = P.setting.str.startswith('trans'); W, Lw = P[~P.lee], P[P.lee]
F = pd.read_csv(IN + r'\r40_referee_robustness\a_gradient_estimators.csv'); X = pd.read_csv(IN + r'\r40_referee_robustness\a_leeward_excess_and_ratios.csv')
g = lambda sub, est: F[(F.subset == sub) & (F.estimator == est)].iloc[0]
CW, CL = '#0072B2', '#E69F00'
fig, (a, b) = plt.subplots(1, 2, figsize=(7.09, 3.2), gridspec_kw=dict(width_ratios=[1.25, 1]))
a.scatter(W.obs_mean_annual_mm, W.chirps_mean_annual_mm, s=16, c=CW, edgecolors='k', linewidths=0.3, label='Windward (54)', zorder=3)
a.scatter(Lw.obs_mean_annual_mm, Lw.chirps_mean_annual_mm, s=18, marker='s', c=CL, edgecolors='k', linewidths=0.3, label='Trans-Himalayan (10)', zorder=3)
x = np.array([100, 6500]); a.plot(x, x, color='0.5', lw=0.7, label='1:1')
lo, lc = np.log(W.obs_mean_annual_mm), np.log(W.chirps_mean_annual_mm); r = g('windward54', 'RMA'); bb = r.point; aa = lc.mean() - bb * lo.mean()
xw = np.array([W.obs_mean_annual_mm.min(), x[1]]); a.plot(xw, np.exp(aa) * xw ** bb, color=CW, lw=1.0, label=f'Windward RMA fit, slope {bb:.2f}')
xe = np.array([x[0], W.obs_mean_annual_mm.min()]); a.plot(xe, np.exp(aa) * xe ** bb, color=CW, lw=0.8, ls='--')
TXT = {'Samar Gaun': (112, 580), 'Manang Bhot': (190, 900), 'Ranipauwa (Muktinath)': (150, 345), 'Chhoser': (300, 225), 'Dhakarjhong': (360, 690), 'Jomsom': (430, 370), 'Thakmarpha': (560, 500),
       'Larke Samdo': (380, 1350), 'Chhekampar': (950, 820), 'Lete': (1750, 1000)}
for _, q in Lw.iterrows():
    a.annotate(q['name'].replace('Ranipauwa (Muktinath)', 'Muktinath'), (q.obs_mean_annual_mm, q.chirps_mean_annual_mm), xytext=TXT[q['name']], textcoords='data', fontsize=7, ha='left', va='center',
               arrowprops=dict(arrowstyle='-', lw=0.4, color='0.35', shrinkA=1, shrinkB=2.5), path_effects=[pe.withStroke(linewidth=1.3, foreground='white')], zorder=5)
a.set_xscale('log'); a.set_yscale('log'); a.set_xlim(100, 6500); a.set_ylim(100, 6500)
for ax_ in (a.xaxis, a.yaxis): ax_.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f'{v:g}')); ax_.set_minor_formatter(matplotlib.ticker.NullFormatter())
a.set_xticks([100, 300, 1000, 3000]); a.set_yticks([100, 300, 1000, 3000])
a.set_xlabel('DHM gauge mean annual precipitation, 2011–2022 (mm)'); a.set_ylabel('CHIRPS v3 mean annual precipitation, same cell (mm)'); a.legend(fontsize=7, frameon=False, loc='upper left')
rng = np.random.default_rng(3)
for i, (d, c, mk, key) in enumerate(((W, CW, 'o', 'windward median CHIRPS/gauge ratio'), (Lw, CL, 's', 'leeward median CHIRPS/gauge ratio'))):
    a_ = X[X.stat.str.startswith(key)].iloc[0]
    b.scatter(i + rng.uniform(-0.12, 0.12, len(d)), d.ratio, s=14, marker=mk, c=c, edgecolors='k', linewidths=0.3, zorder=3)
    b.plot([i - 0.22, i + 0.22], [a_.point] * 2, color='k', lw=1.3, zorder=4)
    b.errorbar(i + 0.3, a_.point, yerr=[[a_.point - a_.year_lo], [a_.year_hi - a_.point]], fmt='none', ecolor='k', elinewidth=1.2, capsize=2)
    b.errorbar(i + 0.38, a_.point, yerr=[[a_.point - a_.station_lo], [a_.station_hi - a_.point]], fmt='none', ecolor='0.55', elinewidth=1.2, capsize=2)
    b.text(i, 3.6, f'median {a_.point:.2f}', ha='center', fontsize=7)
b.axhline(1, color='0.5', lw=0.7); b.set_yscale('log'); b.set_ylim(0.4, 4.0); b.set_yticks([0.5, 0.75, 1, 1.5, 2, 3]); b.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f'{v:g}')); b.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
b.set_xticks([0, 1]); b.set_xticklabels(['Windward (54)', 'Trans-Himalayan (10)']); b.set_xlim(-0.6, 1.7); b.set_ylabel('CHIRPS / gauge mean annual ratio')
b.plot([], [], color='k', lw=1.2, label='95 % interval, years resampled'); b.plot([], [], color='0.55', lw=1.2, label='95 % interval, gauges resampled'); b.legend(fontsize=7, frameon=False, loc='lower right')
for k, ax in enumerate((a, b)): ax.set_title(f'({"ab"[k]})', loc='left', fontsize=7.5, fontweight='bold'); ax.spines[['top', 'right']].set_visible(False)
fig.tight_layout(w_pad=2.5); fig.savefig(OUT + r'\Fig4_rainshadow_overestimation.png'); fig.savefig(OUT + r'\Fig4_rainshadow_overestimation.pdf'); print('ok', round(bb, 3))
