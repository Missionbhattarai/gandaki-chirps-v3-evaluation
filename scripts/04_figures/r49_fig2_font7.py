# Copy of r36_station_metrics_figure.py with all text raised to >= 7 pt (2026-12-24).
"""R36: manuscript Fig. 2, station metrics vs gauge elevation (64 primary gauges), from r10b station-level year-block bootstrap and r30 setting table.
Usage: python -I r36_station_metrics_figure.py <expanded_eval_folder> <new_output_folder>"""
import sys, os
sys.dont_write_bytecode = True
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
IN, OUT = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]); os.makedirs(OUT, exist_ok=False)
plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'axes.linewidth': 0.6, 'savefig.dpi': 600, 'pdf.fonttype': 42})
B = pd.read_csv(IN + r'\r10b_bootstrap\station_level_year_block_bootstrap.csv'); B = B[B.in_primary16]
S = pd.read_csv(IN + r'\r30_gradient\station_mean_annual_obs_vs_chirps.csv'); S = S[S.in_primary].set_index('station_uid')
fig, axs = plt.subplots(1, 4, figsize=(7.09, 2.7), sharey=True)
PAN = [('daily_r', 'Daily r'), ('daily_kge', 'Daily KGE'), ('daily_rel_bias_pct', 'Relative bias (%)'), ('monthly_anom_r', 'Monthly anomaly r')]
for k, (ax, (m, lab)) in enumerate(zip(axs, PAN)):
    d = B[B.metric == m].set_index('station_uid').join(S[['elev_m', 'setting']]); assert len(d) == 64, len(d)
    for st, c, mk in (('windward/southern', '#0072B2', 'o'), ('trans-Himalayan/leeward', '#E69F00', 's')):
        x = d[d.setting == st]
        ax.errorbar(x.point, x.elev_m, xerr=[x.point - x.p2_5, x.p97_5 - x.point], fmt=mk, ms=3, mfc=c, mec='k', mew=0.3, ecolor=c, elinewidth=0.5, capsize=0, alpha=0.9, label={'windward/southern': 'Windward', 'trans-Himalayan/leeward': 'Trans-Himalayan'}[st] if k == 0 else None)
    ax.axvline(np.median(d.point), color='0.3', lw=0.6, ls='--')
    if m == 'daily_rel_bias_pct':
        ax.axvline(0, color='0.6', lw=0.5); ax.set_xscale('function', functions=(lambda v: np.log1p(np.asarray(v) / 100), lambda u: 100 * np.expm1(u)))
        ax.set_xlim(-60, 240); ax.set_xticks([-50, 0, 50, 200]); ax.set_xticklabels(['−50', '0', '+50', '+200']); ax.minorticks_off()
    if m == 'daily_kge': ax.set_xlim(-1.0, 0.65)
    ax.set_xlabel(lab); ax.set_title(f'({"abcd"[k]})', loc='left', fontsize=7.5, fontweight='bold'); ax.spines[['top', 'right']].set_visible(False)
axs[0].set_ylabel('Gauge elevation (m a.s.l.)'); fig.legend(*axs[0].get_legend_handles_labels(), fontsize=7, frameon=False, loc='lower center', ncol=2, bbox_to_anchor=(0.5, -0.01))
axs[2].set_xlabel('Relative bias (%, log-ratio axis)')
kge = B[(B.metric == 'daily_kge') & (B.point < -1.0)]
if len(kge): axs[1].text(-0.98, 150, 'off scale:\n' + ', '.join(f'{n} ({v:.2f})' for n, v in zip(kge.name, kge.point)), fontsize=7, va='bottom')
fig.tight_layout(w_pad=0.8, rect=(0, 0.06, 1, 1)); fig.savefig(OUT + r'\Fig2_station_metrics_vs_elevation.png'); fig.savefig(OUT + r'\Fig2_station_metrics_vs_elevation.pdf'); print('ok', len(kge))
