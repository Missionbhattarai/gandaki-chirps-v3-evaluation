# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""R65: follow-up to r63. (a) yearly ratios at the ten trans-Himalayan gauges; (b) year-bootstrap intervals for 3-day and five-day r.
Usage: python -I r29_run_expanded.py r65_yearly_and_blocks.py <new_output_folder>"""
import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import precip_data as D, eval_lib as L
OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False); lee = [s for s in D.S16 if D.sm.loc[s, 'district'] in ('Mustang', 'Manang') or D.sm.loc[s, 'index_raw'] in ('806', '833')]
ra, ob = {}, {}
for s in lee:
    df = D.build(s, mask='ALL'); y, o, p = L.annual_table(df.index.values.astype('datetime64[D]'), df.obs.values, df.pr.values); n = D.sm.loc[s, 'name'][:12]; ra[n] = pd.Series(p / o, y); ob[n] = pd.Series(o, y)
A, O = pd.DataFrame(ra).sort_index(), pd.DataFrame(ob).sort_index(); A.to_csv(os.path.join(OUT, 'trans_ratio_by_year.csv')); O.to_csv(os.path.join(OUT, 'trans_gauge_total_by_year.csv')); print(A.round(2).to_string()); print(O.round(0).to_string())
print('paired: median ratio 2011-2019 vs 2020-2022 per gauge'); print(pd.DataFrame({'a': A.loc[:2019].median(), 'b': A.loc[2020:].median()}).round(2).T.to_string())
rng = np.random.default_rng(20261229); NY = D.Y1 - D.Y0 + 1; W = np.vstack([np.ones(NY)] + [np.bincount(rng.integers(0, NY, NY), minlength=NY) for _ in range(2000)]); rr = {'3day': [], 'pentad': []}
for s in D.S16:
    df = D.build(s, mask='ALL'); i, j = D.cell_rc(s); y, d, m = df.index.year, df.index.dayofyear, df.index.month
    a = df.groupby([y, (d - 1) // 3]).agg(n=('obs', 'size'), o=('obs', 'sum'), p=('pr', 'sum')); a = a[a.n == 3]
    pk = np.minimum((df.index.day - 1) // 5, 5); b = df.groupby([y, m, pk]).agg(n=('obs', 'size'), o=('obs', 'sum')); full = pd.Series(D.CUBE[:, i, j], D.IDX); q = np.minimum((D.IDX.day - 1) // 5, 5); fs = full.groupby([D.IDX.year, D.IDX.month, q]).agg(['sum', 'size'])
    b = b[b.n >= 4]; f = fs.reindex(b.index); b['o'] = b.o * f['size'].values / b.n; b['p'] = f['sum'].values
    for k, t in (('3day', a), ('pentad', b)):
        yi = t.index.get_level_values(0).values - D.Y0; X = np.stack([np.ones(len(t)), t.o, t.p, t.o ** 2, t.p ** 2, t.o * t.p], 1); S = np.zeros((NY, 6)); np.add.at(S, yi, X); Z = W @ S; Z = Z / Z[:, :1]; rr[k].append((Z[:, 5] - Z[:, 1] * Z[:, 2]) / np.sqrt((Z[:, 3] - Z[:, 1] ** 2) * (Z[:, 4] - Z[:, 2] ** 2)))
pd.DataFrame([dict(scale=k, median=np.median(np.array(v)[:, 0]), lo=np.percentile(np.median(np.array(v)[:, 1:], 0), 2.5), hi=np.percentile(np.median(np.array(v)[:, 1:], 0), 97.5)) for k, v in rr.items()]).pipe(lambda t: (t.to_csv(os.path.join(OUT, 'block_r_intervals.csv'), index=False), print(t.round(3).to_string())))