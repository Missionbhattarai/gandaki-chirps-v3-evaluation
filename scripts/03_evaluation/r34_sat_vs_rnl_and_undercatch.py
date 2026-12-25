# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""Post-hoc comparison of rnl vs sat disaggregation and undercatch adjustment (fixed before obtaining data).
 (1) CHIRPS v3 rnl (ERA5-fraction) vs sat (IMERG-Late-fraction) daily disaggregation at the 64 gauges, 2011-2022: pentad identity, D1 frequency/intensity,
     amount-matched pentad wet days and max-day share, daily r at lag 0/-1.
 (2) Legates-Willmott undercatch factors (CHC diagnostics, 0.5 deg monthly): gauges multiplied by the factor of their cell and month; gradient-compression
     slope and leeward/windward ratios recomputed.
Run via r29 (expanded network). Usage: python -I r29_run_expanded.py r34_sat_vs_rnl_and_undercatch.py <new_output_folder>"""
import sys, os, json, glob
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from PIL import Image
import precip_data as D, eval_lib as L
OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False)
RAW = os.path.join(D.P, '01_Raw_Data', '06_Public_Acquired')
YEARS = np.arange(D.Y0, D.Y1 + 1); NY = len(YEARS); B = 2000; rng = np.random.default_rng(20261222)
W = np.vstack([np.ones(NY)] + [np.bincount(rng.integers(0, NY, NY), minlength=NY) for _ in range(B)])
pct = lambda v, q: float(np.percentile(v[np.isfinite(v)], q))
ST = D.S16; LEE = {s for s in ST if D.sm.loc[s, 'district'] in ('Mustang', 'Manang') or D.sm.loc[s, 'index_raw'] in ('806', '833')}
# ---- sat cube
arr, dd = [], []
for y in YEARS:
    z = np.load(os.path.join(RAW, 'CHIRPS_v3_daily', 'sat', f'chirps_v3_sat_{y}_basinbox.npz')); arr.append(z['precip_mm_day'].astype(np.float64)); dd += list(pd.to_datetime(z['dates']))
SAT = np.concatenate(arr); SIDX = pd.DatetimeIndex(dd)
RNL = D.CUBE[(D.IDX.year >= D.Y0) & (D.IDX.year <= D.Y1)]; RIDX = D.IDX[(D.IDX.year >= D.Y0) & (D.IDX.year <= D.Y1)]
assert (SIDX == RIDX).all() and SAT.shape == RNL.shape
pk = lambda ix: (ix.year * 100 + ix.month) * 10 + np.minimum((ix.day - 1) // 5, 5)
PK = pk(SIDX)


def series(cube, s, lag=0):
    i, j = D.cell_rc(s); c = pd.Series(cube[:, i, j], index=SIDX); c.index = c.index - pd.Timedelta(days=lag); return c


# ---- (1a) pentad identity at gauge cells
idr = []
for s in ST:
    a, b = series(RNL, s).groupby(PK).sum(), series(SAT, s).groupby(PK).sum(); d = (a - b).abs()
    idr.append(dict(station_uid=s, max_abs_pentad_diff_mm=float(d.max()), n_pentads_diff_gt_0p1=int((d > 0.1).sum()), n_pentads=len(d)))
ID = pd.DataFrame(idr); ID.to_csv(os.path.join(OUT, 'A5_pentad_identity_rnl_vs_sat.csv'), index=False, mode='x', encoding='utf-8-sig')


# ---- (1b) D1 for both products (year sufficient statistics as r25)
def ystats(o, p, thr):
    yi = np.searchsorted(YEARS, o.index.year.values); S = np.zeros((NY, 6))
    for k in range(NY):
        m = yi == k; oo, pp = o.values[m], p.values[m]; wo, wp = oo >= thr, pp >= thr
        S[k] = [wo.sum(), wp.sum(), oo[wo].sum(), pp[wp].sum(), oo.sum(), pp.sum()]
    return S


def comps(S):
    No, Np, Wo, Wp, To, Tp = [S[..., i] for i in range(6)]
    with np.errstate(all='ignore'): return np.log(Np / No), np.log((Wp / Np) / (Wo / No))


rows, net = [], []
for thr in (1.0, 2.0):
    acc = {k: [] for k in ('rnl_FR', 'sat_FR', 'rnl_IR', 'sat_IR')}
    for s in ST:
        df = D.build(s, mask='ALL'); o = df.obs; pr = df.pr; ps = series(SAT, s).reindex(df.index)
        fr_r, ir_r = comps(W @ ystats(o, pr, thr)); fr_s, ir_s = comps(W @ ystats(o, ps, thr))
        acc['rnl_FR'].append(fr_r); acc['sat_FR'].append(fr_s); acc['rnl_IR'].append(ir_r); acc['sat_IR'].append(ir_s)
        rows.append(dict(threshold_mm=thr, station_uid=s, name=D.sm.loc[s, 'name'], leeward=s in LEE, FR_rnl=float(np.exp(fr_r[0])), FR_sat=float(np.exp(fr_s[0])), IR_rnl=float(np.exp(ir_r[0])), IR_sat=float(np.exp(ir_s[0])),
                         r_rnl=L.pearson(o, pr), r_sat=L.pearson(o, ps), r_sat_lag1=L.pearson(o, series(SAT, s, lag=-1).reindex(df.index)), r_rnl_lag1=L.pearson(o, series(RNL, s, lag=-1).reindex(df.index))))  # note: see r42_lag_daily_r_fix.py for NaN-safe lag -1 daily r
    A = {k: np.vstack(v) for k, v in acc.items()}
    for k in ('FR', 'IR'):
        mr, ms = np.nanmedian(A['rnl_' + k], 0), np.nanmedian(A['sat_' + k], 0); dlt = np.nanmedian(A['sat_' + k] - A['rnl_' + k], 0)
        net.append(dict(threshold_mm=thr, component=k, median_rnl=float(np.exp(mr[0])), rnl_lo=float(np.exp(pct(mr[1:], 2.5))), rnl_hi=float(np.exp(pct(mr[1:], 97.5))), median_sat=float(np.exp(ms[0])), sat_lo=float(np.exp(pct(ms[1:], 2.5))), sat_hi=float(np.exp(pct(ms[1:], 97.5))),
                        median_paired_ln_diff_sat_minus_rnl=float(dlt[0]), diff_lo=pct(dlt[1:], 2.5), diff_hi=pct(dlt[1:], 97.5), n_stations_sat_closer_to_1=int((np.abs(A['sat_' + k][:, 0]) < np.abs(A['rnl_' + k][:, 0])).sum())))
T1 = pd.DataFrame(rows); T1.to_csv(os.path.join(OUT, 'A5_D1_rnl_vs_sat_by_station.csv'), index=False, mode='x', encoding='utf-8-sig')
N1 = pd.DataFrame(net); N1.to_csv(os.path.join(OUT, 'A5_D1_rnl_vs_sat_network.csv'), index=False, mode='x', encoding='utf-8-sig')
# ---- (1c) amount-matched pentads, both products
mrow = []
for s in ST:
    df = D.build(s, mask='ALL'); df['ps'] = series(SAT, s).reindex(df.index); df['pid'] = pk(df.index)
    full = pd.Series(1, index=SIDX).groupby(PK).size()
    for pid, d in df.groupby('pid'):
        if len(d) != full.get(pid, -1): continue
        to = d.obs.sum()
        for prod, col in (('rnl', 'pr'), ('sat', 'ps')):
            tp = d[col].sum()
            if to >= 5 and tp >= 5 and 0.8 <= tp / to <= 1.25:
                mrow.append(dict(station_uid=s, product=prod, wet_obs=int((d.obs >= 1).sum()), wet_prod=int((d[col] >= 1).sum()), maxshare_obs=d.obs.max() / to, maxshare_prod=d[col].max() / tp))
M = pd.DataFrame(mrow); MS = M.groupby(['product', 'station_uid']).mean(numeric_only=True).groupby('product').median()
MS.to_csv(os.path.join(OUT, 'A5_amount_matched_pentads_summary.csv'), mode='x', encoding='utf-8-sig')
# ---- (2) undercatch
LW = os.path.join(D.P, '01_Raw_Data', '06_Public_Acquired', 'CHIRPS_v3_undercatch')
F = {m: np.array(Image.open(os.path.join(LW, f'legates_corrfactor_0.5Deg.90N90S.{m:02d}.tif')), dtype=np.float64) for m in range(1, 13)}
assert all(f.shape == (360, 720) for f in F.values())


def lwf(s):
    la, lo = D.sm.loc[s, 'lat'], D.sm.loc[s, 'lon']; r, c = int((90 - la) // 0.5), int((lo + 180) // 0.5); return {m: float(F[m][r, c]) for m in range(1, 13)}


def annual(df, col_o='obs', col_p='pr'):
    y, o, p = L.annual_table(df.index.values.astype('datetime64[D]'), df[col_o].values, df[col_p].values); Mx = np.zeros((NY, 3))
    for yy, oo, pp in zip(y, o, p): Mx[int(np.searchsorted(YEARS, yy))] = [1, oo, pp]
    return Mx


def slope_ci(As):
    Wm = np.stack([W * a[:, 0][None, :] for a in As], 2); O = np.stack([a[:, 1] for a in As], 1); C = np.stack([a[:, 2] for a in As], 1); den = Wm.sum(1)
    lo, lc = np.log(np.einsum('byn,yn->bn', Wm, O) / den), np.log(np.einsum('byn,yn->bn', Wm, C) / den)
    x = lo - lo.mean(1, keepdims=True); yv = lc - lc.mean(1, keepdims=True); b = (x * yv).sum(1) / (x * x).sum(1); return float(b[0]), pct(b[1:], 2.5), pct(b[1:], 97.5), lc - lo


ur, Araw, Aadj, Asat = [], {}, {}, {}
for s in ST:
    df = D.build(s, mask='ALL'); f = lwf(s); df['obs_lw'] = df.obs * df.index.month.map(f).values; df['ps'] = series(SAT, s).reindex(df.index)
    Araw[s] = annual(df); Aadj[s] = annual(df, 'obs_lw', 'pr'); Asat[s] = annual(df, 'obs', 'ps')
    m = Araw[s][:, 0] > 0
    ur.append(dict(station_uid=s, name=D.sm.loc[s, 'name'], leeward=s in LEE, lw_min=min(f.values()), lw_max=max(f.values()), lw_annual_weighted=Aadj[s][m, 1].sum() / Araw[s][m, 1].sum(),
                   ratio_raw=Araw[s][m, 2].sum() / Araw[s][m, 1].sum(), ratio_lw_adjusted=Aadj[s][m, 2].sum() / Aadj[s][m, 1].sum(), ratio_sat=Asat[s][m, 2].sum() / Asat[s][m, 1].sum()))
U = pd.DataFrame(ur); U.to_csv(os.path.join(OUT, 'A5_undercatch_by_station.csv'), index=False, mode='x', encoding='utf-8-sig')
srows = []
for name, A in (('raw_gauges_rnl', Araw), ('LW_adjusted_gauges_rnl', Aadj), ('raw_gauges_sat', Asat)):
    b, lo, hi, d = slope_ci([A[s] for s in ST]); lee = np.array([s in LEE for s in ST])
    ml, mw = np.median(d[:, lee], 1), np.median(d[:, ~lee], 1)
    srows.append(dict(variant=name, slope=b, ci_lo=lo, ci_hi=hi, leeward_median_ratio=float(np.exp(ml[0])), lee_lo=float(np.exp(pct(ml[1:], 2.5))), lee_hi=float(np.exp(pct(ml[1:], 97.5))),
                      windward_median_ratio=float(np.exp(mw[0])), wind_lo=float(np.exp(pct(mw[1:], 2.5))), wind_hi=float(np.exp(pct(mw[1:], 97.5)))))
# (3) post hoc: (a) regression-dilution correction of the raw slope for year-sampling noise in ln(mean gauge annual);
#     (b) slope excluding the 4 gauges within 25 km of the CHC 'KATMANDU' entry present in 2011-2024 used-station lists (r39).
nz, lm = [], []
for s in ST:
    a = Araw[s][Araw[s][:, 0] > 0, 1]; nz.append(a.var(ddof=1) / len(a) / a.mean() ** 2); lm.append(np.log(a.mean()))
lam = 1 - np.mean(nz) / np.var(lm, ddof=1); b0 = srows[0]['slope']
srows.append(dict(variant='raw_gauges_rnl_dilution_corrected', slope=b0 / lam, ci_lo=np.nan, ci_hi=np.nan, reliability_lambda=lam))
KTM = {s for s in ST if D.sm.loc[s, 'index_raw'] in ('904', '1004', '1007', '1038')}; assert len(KTM) == 4, KTM
ST4 = [s for s in ST if s not in KTM]; b, lo, hi, _ = slope_ci([Araw[s] for s in ST4]); srows.append(dict(variant='raw_gauges_rnl_excl_4_near_CHC_KATMANDU', slope=b, ci_lo=lo, ci_hi=hi))
S2 = pd.DataFrame(srows); S2.to_csv(os.path.join(OUT, 'A5_slope_and_setting_ratios.csv'), index=False, mode='x', encoding='utf-8-sig')
json.dump(dict(script='r34_sat_vs_rnl_and_undercatch.py', status='post-hoc sensitivity check (sat vs rnl, undercatch)', B=B, seed=20261222), open(os.path.join(OUT, 'run_record.json'), 'x'), indent=1)
pd.set_option('display.width', 250)
print('pentad identity: max diff', ID.max_abs_pentad_diff_mm.max(), 'n pentads >0.1 mm', ID.n_pentads_diff_gt_0p1.sum(), 'of', ID.n_pentads.sum())
print(N1.round(3).to_string()); print(MS.round(3).to_string())
print(T1[T1.threshold_mm == 1][['r_rnl', 'r_sat', 'r_rnl_lag1', 'r_sat_lag1']].median().round(3).to_dict())
print(S2.round(3).to_string()); print(U[U.leeward].round(3).to_string()); print('LW annual-weighted factor median', U.lw_annual_weighted.median().round(3), 'range', U.lw_annual_weighted.min().round(3), U.lw_annual_weighted.max().round(3))
