# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""Gradient compression (D4-net) and a-priori geographic setting, plus DEM-mismatch sensitivity (flagged stations
excluded). Uses precip_data (run via r29 for the expanded network). Usage: python -I r29_run_expanded.py r30_gradient_compression.py <new_output_folder>"""
import sys, os, json
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import precip_data as D, eval_lib as L
OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False)
YEARS = np.arange(D.Y0, D.Y1 + 1); NY = len(YEARS); B = 2000; rng = np.random.default_rng(20261220)
W = np.vstack([np.ones(NY)] + [np.bincount(rng.integers(0, NY, NY), minlength=NY) for _ in range(B)])
LEE_DIST = {'Mustang', 'Manang'}; LEE_IDX = {'806', '833'}   # a priori rain-shadow classification
setting = {s: 'trans-Himalayan/leeward' if (D.sm.loc[s, 'district'] in LEE_DIST or D.sm.loc[s, 'index_raw'] in LEE_IDX) else 'windward/southern' for s in D.S17}
A = {}
for s in D.S17:
    df = D.build(s, mask='ALL'); y, o, p = L.annual_table(df.index.values.astype('datetime64[D]'), df.obs.values, df.pr.values)
    M = np.full((NY, 3), 0.0)
    for yy, oo, pp in zip(y, o, p): M[int(np.searchsorted(YEARS, yy))] = [1, oo, pp]
    A[s] = M


def means(stns):  # (B+1, n) mean annual obs and chirps per station under year weights
    Wm = np.stack([W * A[s][:, 0][None, :] for s in stns], 2)            # (B+1, NY, n)
    O = np.stack([A[s][:, 1] for s in stns], 1); C = np.stack([A[s][:, 2] for s in stns], 1)
    den = Wm.sum(1); return np.einsum('byn,yn->bn', Wm, O) / den, np.einsum('byn,yn->bn', Wm, C) / den


def slope(x, y):
    x = x - x.mean(-1, keepdims=True); y = y - y.mean(-1, keepdims=True); return (x * y).sum(-1) / (x * x).sum(-1)


def summ(v): v = v[np.isfinite(v)]; return float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))


rows = []; per = []
SETS = {'primary_64': D.S16, 'primary_excl_DEM_flagged': [s for s in D.S16 if not bool(D.sm.loc[s, 'dem_flag'])], 'primary_plus_near_boundary': D.S17,
        'primary_windward_only': [s for s in D.S16 if setting[s] == 'windward/southern']}
for name, st in SETS.items():
    Om, Cm = means(st); lo_, lc_ = np.log(Om), np.log(Cm); b = slope(lo_, lc_)
    jk = [float(slope(np.delete(lo_[0], k), np.delete(lc_[0], k))) for k in range(len(st))]
    r = float(np.corrcoef(lo_[0], lc_[0])[0, 1])
    rows.append(dict(station_set=name, n=len(st), slope_lnC_on_lnO=float(b[0]), ci_lo=summ(b[1:])[0], ci_hi=summ(b[1:])[1], loso_min=min(jk), loso_max=max(jk), r_spatial=r,
                     obs_range_mm=f'{Om[0].min():.0f}-{Om[0].max():.0f}', chirps_range_mm=f'{Cm[0].min():.0f}-{Cm[0].max():.0f}',
                     obs_cv=float(Om[0].std() / Om[0].mean()), chirps_cv=float(Cm[0].std() / Cm[0].mean())))
    if name == 'primary_plus_near_boundary':
        for k, s in enumerate(st):
            per.append(dict(station_uid=s, index=D.sm.loc[s, 'index_raw'], name=D.sm.loc[s, 'name'], district=D.sm.loc[s, 'district'], elev_m=D.sm.loc[s, 'elevation_m'], setting=setting[s], in_primary=s in D.S16,
                            dem_flag=bool(D.sm.loc[s, 'dem_flag']), n_years=int(A[s][:, 0].sum()), obs_mean_annual_mm=Om[0, k], chirps_mean_annual_mm=Cm[0, k], ratio=Cm[0, k] / Om[0, k]))
T = pd.DataFrame(rows); T.to_csv(os.path.join(OUT, 'D4net_gradient_compression_slopes.csv'), index=False, mode='x', encoding='utf-8-sig')
PS = pd.DataFrame(per); PS.to_csv(os.path.join(OUT, 'station_mean_annual_obs_vs_chirps.csv'), index=False, mode='x', encoding='utf-8-sig')
# bias by a-priori setting (primary), with year-block interval on the median ln ratio
g = []
for st_name in ('windward/southern', 'trans-Himalayan/leeward'):
    st = [s for s in D.S16 if setting[s] == st_name]; Om, Cm = means(st); m = np.nanmedian(np.log(Cm / Om), 1)
    g.append(dict(setting=st_name, n=len(st), median_ratio=float(np.exp(m[0])), lo=float(np.exp(summ(m[1:])[0])), hi=float(np.exp(summ(m[1:])[1]))))
G = pd.DataFrame(g); G.to_csv(os.path.join(OUT, 'bias_by_geographic_setting.csv'), index=False, mode='x', encoding='utf-8-sig')
json.dump(dict(script='r30_gradient_compression.py', B=B, seed=20261220, period=[int(D.Y0), int(D.Y1)], leeward_rule='district Mustang/Manang or index 806/833'), open(os.path.join(OUT, 'run_record.json'), 'x'), indent=1)
pd.set_option('display.width', 250); print(T.round(3).to_string()); print(G.round(3).to_string())
print(PS[PS.setting != 'windward/southern'].round(2).to_string())
