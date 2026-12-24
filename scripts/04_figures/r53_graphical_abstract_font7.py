# Copy of r44_graphical_abstract.py with all text raised to >= 7 pt (2026-12-24).
"""R44: graphical abstract (JHRS: required; >=1328 px wide, readable at 13 cm). Reads r30 station table, r34 amount-matched pentads summary. 13 x 5.6 cm, 600 dpi PNG + PDF + TIFF.
Usage: python -I r44_graphical_abstract.py <expanded_eval_folder> <new_output_folder>"""
import sys, os
sys.dont_write_bytecode = True
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
IN, OUT = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]); os.makedirs(OUT, exist_ok=False)
plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'axes.linewidth': 0.6, 'savefig.dpi': 600, 'pdf.fonttype': 42})
S = pd.read_csv(IN + r'\r30_gradient\station_mean_annual_obs_vs_chirps.csv'); S = S[S.in_primary]; lee = S.setting.str.startswith('trans')
M = pd.read_csv(IN + r'\r34_sat_vs_rnl_undercatch\A5_amount_matched_pentads_summary.csv').set_index('product')
CW, CL = '#0072B2', '#E69F00'
fig = plt.figure(figsize=(13 / 2.54, 6.4 / 2.54))
a = fig.add_axes([0.115, 0.25, 0.34, 0.55]); b = fig.add_axes([0.62, 0.25, 0.35, 0.55])
fig.text(0.5, 0.95, 'CHIRPS v3.0 vs 64 DHM rain gauges, Gandaki River Basin, Nepal (2011–2022)', ha='center', va='top', fontsize=7.2, fontweight='bold')
a.scatter(S[~lee].obs_mean_annual_mm, S[~lee].chirps_mean_annual_mm, s=9, c=CW, edgecolors='k', linewidths=0.25, label='Windward (54): ratio 1.00')
a.scatter(S[lee].obs_mean_annual_mm, S[lee].chirps_mean_annual_mm, s=10, marker='s', c=CL, edgecolors='k', linewidths=0.25, label='Trans-Himalayan (10): ratio 1.36')
a.plot([100, 6500], [100, 6500], color='0.5', lw=0.6); a.set_xscale('log'); a.set_yscale('log'); a.set_xlim(100, 6500); a.set_ylim(100, 6500)
for ax_ in (a.xaxis, a.yaxis): ax_.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f'{v:g}')); ax_.set_minor_formatter(matplotlib.ticker.NullFormatter())
a.set_xticks([100, 300, 1000, 3000]); a.set_yticks([100, 300, 1000, 3000])
a.set_xlabel('Gauge mean annual (mm)'); a.set_ylabel('CHIRPS mean annual (mm)'); a.legend(fontsize=7, loc='lower right', handletextpad=0.2, borderaxespad=0.2, frameon=True, framealpha=0.95, edgecolor='none', borderpad=0.3)
a.set_title('Rain-shadow totals overestimated', fontsize=7, loc='left')
v = [3.32, M.loc['sat', 'wet_prod'], M.loc['rnl', 'wet_prod']]; assert abs(M.loc['rnl', 'wet_obs'] - 3.32) < 0.01
b.bar([0, 1, 2], v, color=['0.45', '#56B4E9', '#0072B2'], width=0.62)
for i, x in enumerate(v): b.text(i, x + 0.08, f'{x:.1f}', ha='center', fontsize=7)
b.set_xticks([0, 1, 2]); b.set_xticklabels(['Gauge', 'CHIRPS sat\n(IMERG split)', 'CHIRPS rnl\n(ERA5 split)'], fontsize=7); b.set_ylim(0, 5.4)
b.set_ylabel('Wet days per 5-day period\n(periods with matching totals)'); b.set_title('Too many light-rain days in daily values', fontsize=7, loc='left')
for ax in (a, b): ax.spines[['top', 'right']].set_visible(False)
fig.text(0.5, 0.025, 'Advice: use pentad or monthly CHIRPS v3; interpret trans-Himalayan totals with caution', ha='center', fontsize=7, style='italic')
for e in ('png', 'pdf', 'tiff'): fig.savefig(OUT + rf'\Graphical_abstract.{e}', **({'pil_kwargs': {'compression': 'tiff_lzw'}} if e == 'tiff' else {}))
from PIL import Image; print('ok', Image.open(OUT + r'\Graphical_abstract.png').size)
