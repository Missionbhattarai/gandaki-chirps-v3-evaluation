# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""R64: CHPclim v2 and CHIRPS v3 against gauge normals for the same period, 1991-2020 (post hoc, descriptive).
Usage: GX_SET=primary GX_PERIOD=1991-2020 python -I r29_run_expanded.py r64_matched_climatology.py <new_output_folder>"""
import sys, os, json
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import precip_data as D, eval_lib as L
OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False); assert (D.Y0, D.Y1) == (1991, 2020)
CL = np.load(os.path.join(D.P, '01_Raw_Data', '06_Public_Acquired', 'CHPclim_v2_monthly', 'chpclim_v2_1991-2020_monthly_basinbox.npz'))['precip_mm_month'].astype(float); rows = []
ym = D.IDX.year.values * 100 + D.IDX.month.values
for s in D.S16:
    df = D.build(s, mask='ALL'); y, m, o, p = L.monthly_valid_table(df.index.values.astype('datetime64[D]'), df.obs.values, df.pr.values); i, j = D.cell_rc(s); ser = D.CUBE[:, i, j]; full = pd.Series(ser).groupby(ym).sum()
    n = [int((m == k).sum()) for k in range(1, 13)]; G = sum(o[m == k].mean() for k in range(1, 13)); C = sum(p[m == k].mean() for k in range(1, 13)); F = sum(np.mean([full[a * 100 + k] for a in y[m == k]]) for k in range(1, 13))
    lee = D.sm.loc[s, 'district'] in ('Mustang', 'Manang') or D.sm.loc[s, 'index_raw'] in ('806', '833'); rows.append(dict(name=D.sm.loc[s, 'name'], lee=lee, min_years=min(n), gauge_mm=G, r_CHIRPS=C / G, r_CHPclim=C / G * CL[:, i, j].sum() / F))
T = pd.DataFrame(rows); T.to_csv(os.path.join(OUT, 'matched_normals_1991_2020.csv'), index=False); rng = np.random.default_rng(20261228); med = lambda v: np.exp(np.median(np.log(v), axis=-1)); rec = {}
for mn in (15, 20, 24):
    for l in (False, True):
        g = T[(T.lee == l) & (T.min_years >= mn)]
        if len(g) < 3: print(mn, l, len(g)); continue
        J = rng.integers(0, len(g), (20000, len(g)))
        for k in ('r_CHPclim', 'r_CHIRPS'): v = g[k].values; q = np.percentile(med(v[J]), [2.5, 97.5]); rec[f'{mn}|{"trans" if l else "wind"}|{k}'] = [len(g), round(float(med(v)), 3), *[round(float(a), 3) for a in q]]; print(mn, 'trans' if l else 'windward', k, rec[f'{mn}|{"trans" if l else "wind"}|{k}'])
        print('   paired median CHIRPS/CHPclim', round(float(med((g.r_CHIRPS / g.r_CHPclim).values)), 3))
print(T[T.lee].round(3).to_string()); json.dump(rec, open(os.path.join(OUT, 'run_record.json'), 'x'), indent=1)