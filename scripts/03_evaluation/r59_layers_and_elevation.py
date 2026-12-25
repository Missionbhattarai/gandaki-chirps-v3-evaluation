# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""Layer and elevation-band analysis (post hoc, 2026-12-25). Part E: CHIRPS/gauge ratio by elevation band and setting. Part L: the same ratio for the three layers of
CHIRPS v3 (CHPclim v2 climatology, CHIRP v3 satellite only, CHIRPS v3 with gauges). Read-only on inputs, new output folder only.
Usage: GX_SET=primary GX_PERIOD=2011-2022 python -I r29_run_expanded.py r59_layers_and_elevation.py <new_output_folder>"""
import sys, os, json
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy.stats import spearmanr
import precip_data as D, eval_lib as L
OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False)
PUB = os.path.join(D.P, '01_Raw_Data', '06_Public_Acquired'); B = int(os.environ.get('GX_B', 5000)); rng = np.random.default_rng(20261225)
S = pd.read_csv(os.path.join(D.PD, 'evaluation_2011_2022', 'r30_gradient', 'station_mean_annual_obs_vs_chirps.csv'), dtype={'index': str})
S = S[S.in_primary].copy(); S['lee'] = S.setting.str.startswith('trans'); assert len(S) == 64
c = np.load(os.path.join(PUB, 'CHPclim_v2_monthly', 'chpclim_v2_1991-2020_monthly_basinbox.npz')); h = np.load(os.path.join(PUB, 'CHIRP_v3_monthly', 'chirp_v3_monthly_2011-2022_basinbox.npz'))
CL, CH = c['precip_mm_month'].astype(float), h['precip_mm_month'].astype(float); KY = h['keys'][:, 0]
i0, j0 = zip(*[D.cell_rc(s) for s in S.station_uid]); assert CL[:, i0, j0].min() >= 0 and CH[:, i0, j0].min() >= 0, 'no-data at a gauge cell'
yr = D.IDX.year.values; K, H, C, HJ, CJ, KJ = [], [], [], [], [], []
for s, i, j in zip(S.station_uid, i0, j0):
    df = D.build(s, mask='ALL'); y, o, p = L.annual_table(df.index.values.astype('datetime64[D]'), df.obs.values, df.pr.values)
    assert abs(o.mean() - S.set_index('station_uid').obs_mean_annual_mm[s]) < 0.01 and abs(p.mean() - S.set_index('station_uid').chirps_mean_annual_mm[s]) < 0.01, s
    C.append(np.mean([D.CUBE[yr == q, i, j].sum() for q in y])); H.append(np.mean([CH[KY == q, i, j].sum() for q in y])); K.append(CL[:, i, j].sum())
S['chirps_full_mm'], S['chirp_full_mm'], S['chpclim_mm'] = C, H, K
S['r_CHIRPS'] = S.ratio; S['r_CHIRP'] = S.ratio * S.chirp_full_mm / S.chirps_full_mm; S['r_CHPclim'] = S.ratio * S.chpclim_mm / S.chirps_full_mm
S.to_csv(os.path.join(OUT, 'layer_ratios_by_station.csv'), index=False, mode='x', encoding='utf-8-sig')
LAY = ['r_CHPclim', 'r_CHIRP', 'r_CHIRPS']; med = lambda v: float(np.exp(np.median(np.log(v))))
S['band'] = pd.cut(S.elev_m, [0, 500, 1000, 1500, 2000, 3000, 4000], labels=['0-500', '500-1000', '1000-1500', '1500-2000', '2000-3000', '3000-4000'])
rows = []
for (b, l), g in S.groupby(['band', 'lee'], observed=True):
    rows.append(dict(band=b, setting='trans' if l else 'windward', n=len(g), below1=int((g.ratio < 1).sum()), lo=g.ratio.min(), hi=g.ratio.max(), gauge_mm=g.obs_mean_annual_mm.median(), **{k: med(g[k]) for k in LAY}))
E = pd.DataFrame(rows); E.to_csv(os.path.join(OUT, 'ratio_by_band.csv'), index=False, mode='x', encoding='utf-8-sig')
W = S[~S.lee]; rho = {'windward_ratio_vs_elev': spearmanr(W.elev_m, W.ratio), 'windward_ratio_vs_gauge_total': spearmanr(W.obs_mean_annual_mm, W.ratio)}
rows = []
for nm, g in (('windward', W), ('trans', S[S.lee]), ('all', S)):
    x = np.log(g.obs_mean_annual_mm.values); idx = rng.integers(0, len(g), (B, len(g)))
    if nm == 'all': idx = np.concatenate([np.where(~S.lee)[0][rng.integers(0, 54, (B, 54))], np.where(S.lee)[0][rng.integers(0, 10, (B, 10))]], 1)
    for k in LAY:
        r = np.log(g[k].values); y = x + r; q = np.percentile(np.median(r[idx], 1), [2.5, 97.5]); f = lambda a, b: ((a - a.mean(-1, keepdims=True)) * (b - b.mean(-1, keepdims=True))).sum(-1)
        ols = lambda a, b: f(a, b) / f(a, a); rma = lambda a, b: np.sqrt(f(b, b) / f(a, a)); X, Y = x[idx], y[idx]
        rows.append(dict(set=nm, layer=k, n=len(g), median=np.exp(np.median(r)), lo=np.exp(q[0]), hi=np.exp(q[1]), OLS=ols(x, y), OLS_lo=np.percentile(ols(X, Y), 2.5), OLS_hi=np.percentile(ols(X, Y), 97.5),
                         RMA=rma(x, y), RMA_lo=np.percentile(rma(X, Y), 2.5), RMA_hi=np.percentile(rma(X, Y), 97.5), spearman_with_CHIRPS=spearmanr(r, np.log(g.r_CHIRPS)).statistic))
T = pd.DataFrame(rows); T.to_csv(os.path.join(OUT, 'layers_by_setting.csv'), index=False, mode='x', encoding='utf-8-sig')
t = T[T.set == 'trans'].set_index('layer')['median'].map(np.log); share = dict(climatology=t.r_CHPclim / t.r_CHIRPS, after_satellite=t.r_CHIRP / t.r_CHIRPS)
json.dump(dict(script='r59', B=B, seed=20261225, rho={k: [float(v.statistic), float(v.pvalue)] for k, v in rho.items()}, share_of_trans_ln_excess=share), open(os.path.join(OUT, 'run_record.json'), 'x'), indent=1)
pd.set_option('display.width', 250, 'display.max_columns', 30); print(E.round(2).to_string()); print(T.round(3).to_string()); print(rho); print(share)
print(S[S.lee | S.name.isin(['Dhunche', 'Thamachit', 'Lumle', 'Kuhun', 'Pamdur'])][['name', 'elev_m', 'obs_mean_annual_mm'] + LAY].round(2).to_string())
