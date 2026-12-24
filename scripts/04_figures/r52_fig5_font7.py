# Copy of r38_period_figure.py with all text raised to >= 7 pt (2026-12-24).
"""R38: manuscript Fig. 6, secondary 1981-2022 analysis (r31 outputs only): skill by period for gauges probably vs not in CHC used-station lists, and 2011-2022 representativeness.
Usage: python -I r38_period_figure.py <r31_folder> <new_output_folder>"""
import sys, os
sys.dont_write_bytecode = True
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
IN, OUT = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]); os.makedirs(OUT, exist_ok=False)
plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'axes.linewidth': 0.6, 'savefig.dpi': 600, 'pdf.fonttype': 42})
S = pd.read_csv(IN + r'\skill_by_period_station.csv')
S['grp'] = np.where((S.tier == 'PROBABLE') & (S.in_used_list_pre2011_sampled > 0), 'probable', 'not')   # same grouping as r31 (POSSIBLE counted as not matched)
G = pd.read_csv(IN + r'\skill_by_period_group_summary.csv')
PER = ['P1_1981_1995', 'P2_1996_2010', 'P3_2011_2022']; PL = ['1981–1995', '1996–2010', '2011–2022']
GR = [('probable', 'Probable name/location match in sampled pre-2011 CHC lists', '#D55E00', 'D'), ('not', 'No probable match (incl. possible)', '#0072B2', 'o')]
fig, ax = plt.subplots(1, 3, figsize=(7.09, 2.6), gridspec_kw=dict(width_ratios=[1, 1, 0.9]))
rng = np.random.default_rng(1)
for k, (m, lab) in enumerate((('daily_r', 'Daily r'), ('monthly_anom_r', 'Monthly anomaly r'))):
    A = ax[k]
    for gi, (g, gl, c, mk) in enumerate(GR):
        d = S[S.grp == g]; nst = d.station_uid.nunique(); assert nst in (23, 26), nst
        chk = G[(G.group == ('probable_in_pre2011_lists' if g == 'probable' else 'not_matched')) & (G.metric == m)]
        for pi, p in enumerate(PER):
            v = d[d.period == p][m].dropna().values; x = pi + (gi - 0.5) * 0.32
            A.plot(x + rng.uniform(-0.07, 0.07, len(v)), v, mk, ms=2.2, mfc=c, mec='none', alpha=0.45)
            A.plot([x - 0.12, x + 0.12], [np.median(v)] * 2, color=c, lw=1.6)
        A.plot([], [], mk, ms=3.5, mfc=c, mec='none', label=f'{gl} ({nst})')
    A.set_xticks(range(3)); A.set_xticklabels(PL); A.set_ylabel(lab); A.set_xlim(-0.55, 2.55)
    A.axvspan(1.5, 2.55, color='0.93', zorder=0, lw=0)
    A.set_title(f'({"ab"[k]})', loc='left', fontsize=7.5, fontweight='bold'); A.spines[['top', 'right']].set_visible(False)
ax[0].text(2.0, 1.01, 'no matching entry in\n2011–2024 CHC lists', transform=ax[0].get_xaxis_transform(), ha='center', va='bottom', fontsize=7, color='0.35')
R = pd.read_csv(IN + r'\representativeness_2011_2022_vs_1981_2010.csv'); v = R.annual_change_pct.dropna()
c = ax[2]; n_out = int((v.abs() > 40).sum()); c.hist(np.clip(v, -39.9, 39.9), bins=np.arange(-40, 42.5, 5), color='0.6', ec='white', lw=0.4); c.axvline(v.median(), color='k', lw=0.8, ls='--')
c.text(v.median() + 2, c.get_ylim()[1] * 0.92, f'median {v.median():+.1f} %\n(n = {len(v)}; {n_out} beyond ±40 %\nshown in edge bins)'.replace('-', '−'), fontsize=7, va='top')
c.set_xlabel('Annual total, 2011–2022 vs 1981–2010 (%)'); c.set_ylabel('Gauges'); c.set_title('(c)', loc='left', fontsize=7.5, fontweight='bold'); c.spines[['top', 'right']].set_visible(False)
fig.legend(*ax[0].get_legend_handles_labels(), loc='lower center', ncol=2, frameon=False, fontsize=7, bbox_to_anchor=(0.40, -0.01))
fig.tight_layout(w_pad=1.2, rect=(0, 0.07, 1, 1)); fig.savefig(OUT + r'\Fig6_period_and_independence.png'); fig.savefig(OUT + r'\Fig6_period_and_independence.pdf')
print('ok', len(v), round(v.median(), 2), (v.abs() > 40).sum())
