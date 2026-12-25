# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""R67: small follow-ups to r63: Q with undercatch-adjusted gauges, matched-period counts, long-record rain-shadow gauges.
Usage: python -I r29_run_expanded.py r67_followups.py <new_output_folder>"""
import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import precip_data as D
OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False); E = os.path.join(D.PD, 'evaluation_2011_2022')
U = pd.read_csv(os.path.join(E, 'r34_sat_vs_rnl_undercatch', 'A5_undercatch_by_station.csv')).set_index('station_uid'); R = pd.read_csv(os.path.join(D.PD, 'contrast_checks', 'r63', 'bias_reconciliation.csv')).set_index('station_uid'); g = R.gauge_mm * (U.ratio_raw / U.ratio_lw_adjusted).reindex(R.index); l = R.lee
kg = g[~l].median() / g[l].median(); kc = R.chirps_mm[~l].median() / R.chirps_mm[l].median(); print('undercatch-adjusted KG, KC, Q', round(kg, 3), round(kc, 3), round(kc / kg, 3))
rows = []; pk = np.minimum((D.IDX.day - 1) // 5, 5); key = D.IDX.year * 1000 + D.IDX.month * 10 + pk; size = pd.Series(1, D.IDX).groupby(key).size()
for s in D.S16:
    df = D.build(s, mask='ALL'); k = df.index.year * 1000 + df.index.month * 10 + np.minimum((df.index.day - 1) // 5, 5); a = df.groupby(k).agg(n=('obs', 'size'), o=('obs', 'sum'), p=('pr', 'sum')); full = size.reindex(a.index).values; a = a[(a.n.values == full) & (a.o >= 5) & (a.p >= 5)]; m = a[(a.p / a.o).between(0.8, 1.25)]; rows.append((D.sm.loc[s, 'name'], bool(l[s]), len(m), float((m.n == 5).mean())))
T = pd.DataFrame(rows, columns=['name', 'lee', 'n_matched', 'share_5day']); T.to_csv(os.path.join(OUT, 'matched_period_counts.csv'), index=False); print('total', T.n_matched.sum()); print(T.groupby('lee').n_matched.agg(['sum', 'min', 'median', 'max'])); print('share of periods with exactly five days', round(T.share_5day.median(), 3))
import glob
for f in glob.glob(os.path.join(D.PD, '**', 'representativeness_2011_2022_vs_1981_2010.csv'), recursive=True): q = pd.read_csv(f); lee = R.name[l].tolist(); q = q.dropna(subset=['annual_change_pct']); w = q[q.name.isin(lee)]; print(f[-90:], len(q), 'rain-shadow', len(w), w[['name', 'annual_change_pct']].round(1).values.tolist(), 'IQR', np.percentile(q.annual_change_pct, [25, 75]).round(1)); break