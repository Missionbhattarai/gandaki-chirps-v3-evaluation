# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""R42: corrects r34 lag -1 daily r (r34 passed series with a leading NaN to eval_lib.pearson, which does not drop NaN; only 3/64 gauges were valid).
Daily r at lag 0 and lag -1 (CHIRPS day d-1 against gauge date d, as in r34 series(lag=-1)) for rnl and sat, pairwise-complete days, 64 gauges, 2011-2022.
Usage (via r29): python -I r29_run_expanded.py r42_lag_daily_r_fix.py <new_output_folder>"""
import sys, os, json
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import precip_data as D
OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False)
RAW = os.path.join(D.P, '01_Raw_Data', '06_Public_Acquired')
YEARS = range(D.Y0, D.Y1 + 1); arr, dd = [], []
for y in YEARS:
    z = np.load(os.path.join(RAW, 'CHIRPS_v3_daily', 'sat', f'chirps_v3_sat_{y}_basinbox.npz')); arr.append(z['precip_mm_day'].astype(np.float64)); dd += list(pd.to_datetime(z['dates']))
SAT = np.concatenate(arr); SIDX = pd.DatetimeIndex(dd); m = (D.IDX.year >= D.Y0) & (D.IDX.year <= D.Y1); RNL = D.CUBE[m]; assert (D.IDX[m] == SIDX).all()
def ser(cube, s, lag):
    i, j = D.cell_rc(s); c = pd.Series(cube[:, i, j], index=SIDX); c.index = c.index - pd.Timedelta(days=lag); return c
def r(o, p):
    k = o.notna() & p.notna(); return float(np.corrcoef(o[k], p[k])[0, 1]), int(k.sum())
rows = []
for s in D.S16:
    df = D.build(s, mask='ALL'); o = df.obs
    row = dict(station_uid=s, name=D.sm.loc[s, 'name'])
    for nm, cube in (('rnl', RNL), ('sat', SAT)):
        for lag in (0, -1):
            row[f'r_{nm}_lag{lag}'], row[f'n_{nm}_lag{lag}'] = r(o, ser(cube, s, lag).reindex(df.index))
    rows.append(row)
T = pd.DataFrame(rows); T.to_csv(os.path.join(OUT, 'daily_r_lag0_lagm1_rnl_sat.csv'), index=False, mode='x', encoding='utf-8-sig')
S = dict(n_gauges=len(T), **{c: float(T[c].median()) for c in T.columns if c.startswith('r_')},
         rnl_lagm1_minus_lag0_median=float((T['r_rnl_lag-1'] - T.r_rnl_lag0).median()), rnl_n_improve=int((T['r_rnl_lag-1'] > T.r_rnl_lag0).sum()),
         sat_lagm1_minus_lag0_median=float((T['r_sat_lag-1'] - T.r_sat_lag0).median()), sat_n_improve=int((T['r_sat_lag-1'] > T.r_sat_lag0).sum()),
         sat_lagm1_minus_rnl_lag0_median=float((T['r_sat_lag-1'] - T.r_rnl_lag0).median()), n_sat_lagm1_gt_rnl_lag0=int((T['r_sat_lag-1'] > T.r_rnl_lag0).sum()))
json.dump(dict(script='r42_lag_daily_r_fix.py', summary=S), open(os.path.join(OUT, 'run_record.json'), 'x'), indent=1)
print(json.dumps(S, indent=1)); print('min n days', T.filter(regex='^n_').min().min())
