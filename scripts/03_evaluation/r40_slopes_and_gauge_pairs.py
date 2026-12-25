# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""R40 (post hoc, added after the main results). 64 primary gauges, 2011-2022, rnl, mask ALL, containing cell.
 (a) Gradient relation fitted symmetrically: OLS(y|x), inverse OLS(x|y), reduced major axis (RMA), Deming with error-variance ratio from year-sampling noise;
     year-block and station bootstrap; leeward excess measured as residual from the windward-only RMA line (setting contrast that does not depend on slope).
 (b) Even-split pentads: share of CHIRPS pentads (>0 total) whose daily values are all equal (ERA5 pentad total zero -> even split per Funk et al. 2026).
 (c) Point-vs-area wet-day test: gauge pairs <= 5 km apart; wet-day frequency of the pair mean vs each single gauge vs CHIRPS (pair-mean cell).
 (d) Monsoon-only daily skill: JJAS daily r per gauge; categorical HSS/SEDI medians from r10 categorical_long (reported, not recomputed).
 (e) Leeward ratio without Lete; station-resampled interval of leeward/windward medians.
Usage (via r29): python -I r29_run_expanded.py r40_slopes_and_gauge_pairs.py <new_output_folder>"""
import sys, os, json, itertools
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import precip_data as D, eval_lib as L
OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False)
YEARS = np.arange(D.Y0, D.Y1 + 1); NY = len(YEARS); B = 2000; rng = np.random.default_rng(20261223)
pct = lambda v, q: float(np.nanpercentile(v, q))
ST = list(D.S16); assert len(ST) == 64
LEE = np.array([D.sm.loc[s, 'district'] in ('Mustang', 'Manang') or D.sm.loc[s, 'index_raw'] in ('806', '833') for s in ST])
DF = {s: D.build(s, mask='ALL') for s in ST}
# ---- annual matrices (year x station): valid flag, obs, chirps
V = np.zeros((NY, 64)); O = np.zeros((NY, 64)); C = np.zeros((NY, 64))
for k, s in enumerate(ST):
    y, o, p = L.annual_table(DF[s].index.values.astype('datetime64[D]'), DF[s].obs.values, DF[s].pr.values)
    for yy, oo, pp in zip(y, o, p): i = int(np.searchsorted(YEARS, yy)); V[i, k], O[i, k], C[i, k] = 1, oo, pp


def means(w):  # w: year weights (NY,) -> ln mean obs, ln mean chirps per station
    W = V * w[:, None]; den = W.sum(0); return np.log((W * O).sum(0) / den), np.log((W * C).sum(0) / den)


def noise_var(w=None):  # year-sampling variance of ln means (delta method), per station
    out = []
    for k in range(64):
        m = V[:, k] > 0; o, c = O[m, k], C[m, k]; n = m.sum(); out.append((o.var(ddof=1) / n / o.mean() ** 2, c.var(ddof=1) / n / c.mean() ** 2))
    return np.array(out)


NV = noise_var()


def fits(x, y, nvx=None, nvy=None):
    x0, y0 = x - x.mean(), y - y.mean(); sxx, syy, sxy = (x0 * x0).mean(), (y0 * y0).mean(), (x0 * y0).mean()
    ols = sxy / sxx; inv = syy / sxy; rma = np.sign(sxy) * np.sqrt(syy / sxx); r = sxy / np.sqrt(sxx * syy); out = dict(OLS=ols, inverse_OLS=inv, RMA=rma, r=r)
    if nvx is not None:
        sxx_c = sxx - nvx.mean(); lam = nvy.mean() / nvx.mean()   # Deming with ratio of year-sampling noise variances, x variance deattenuated
        out['OLS_deattenuated'] = sxy / sxx_c
        out['Deming'] = (syy - lam * sxx + np.sqrt((syy - lam * sxx) ** 2 + 4 * lam * sxy ** 2)) / (2 * sxy)
        out['reliability_x'] = sxx_c / sxx
    return out


rows = []
SUBS = {'all64': np.ones(64, bool), 'windward54': ~LEE, 'leeward10': LEE}
lo0, lc0 = means(np.ones(NY))
WY = [np.ones(NY)] + [np.bincount(rng.integers(0, NY, NY), minlength=NY).astype(float) for _ in range(B)]
SB = [np.arange(64)] + [rng.integers(0, 64, 64) for _ in range(B)]
for nm, msk in SUBS.items():
    pt = fits(lo0[msk], lc0[msk], NV[msk, 0], NV[msk, 1])
    yb = [fits(*[a[msk] for a in means(w)]) for w in WY[1:]]
    sb = []
    for idx in SB[1:]:
        idx = idx[msk[idx]]
        if len(idx) >= 5 and np.unique(idx).size >= 4: sb.append(fits(lo0[idx], lc0[idx], NV[idx, 0], NV[idx, 1]))
    for key in ('OLS', 'inverse_OLS', 'RMA', 'Deming', 'OLS_deattenuated', 'r'):
        a = np.array([f[key] for f in yb if key in f]); b = np.array([f[key] for f in sb])
        rows.append(dict(subset=nm, n=int(msk.sum()), estimator=key, point=pt[key], year_lo=pct(a, 2.5) if len(a) else np.nan, year_hi=pct(a, 97.5) if len(a) else np.nan, station_lo=pct(b, 2.5), station_hi=pct(b, 97.5)))
    rows.append(dict(subset=nm, n=int(msk.sum()), estimator='reliability_x', point=pt['reliability_x']))
F = pd.DataFrame(rows); F.to_csv(os.path.join(OUT, 'a_gradient_estimators.csv'), index=False, mode='x', encoding='utf-8-sig')
# leeward excess relative to windward RMA line
def lee_excess(lo, lc, idx=None):
    w = ~LEE if idx is None else (~LEE[idx]); l = LEE if idx is None else LEE[idx]; x, y = (lo, lc) if idx is None else (lo[idx], lc[idx])
    if w.sum() < 5 or l.sum() < 2: return np.nan
    f = fits(x[w], y[w]); res = y - (y[w].mean() + f['RMA'] * (x - x[w].mean())); return float(np.median(res[l]))
pt = lee_excess(lo0, lc0); ya = [lee_excess(*means(w)) for w in WY[1:]]; sa = [lee_excess(lo0, lc0, idx) for idx in SB[1:]]
LX = pd.DataFrame([dict(stat='leeward median log-residual from windward RMA line, as ratio', point=np.exp(pt), year_lo=np.exp(pct(ya, 2.5)), year_hi=np.exp(pct(ya, 97.5)), station_lo=np.exp(pct(sa, 2.5)), station_hi=np.exp(pct(sa, 97.5)))])
# (e) leeward/windward median ratio, station-resampled; without Lete
rat = lc0 - lo0; names = np.array([D.sm.loc[s, 'name'] for s in ST])
def medr(idx, m): v = rat[idx][m[idx]]; return np.exp(np.median(v)) if len(v) else np.nan
for lab, m in (('leeward', LEE), ('windward', ~LEE), ('leeward_without_Lete', LEE & (names != 'Lete'))):
    b = [medr(idx, m) for idx in SB[1:]]; yb = [np.exp(np.median((lambda a: a[1] - a[0])(means(w))[m])) for w in WY[1:]]
    LX = pd.concat([LX, pd.DataFrame([dict(stat=f'{lab} median CHIRPS/gauge ratio (n={int(m.sum())})', point=np.exp(np.median(rat[m])), year_lo=pct(yb, 2.5), year_hi=pct(yb, 97.5), station_lo=pct(b, 2.5), station_hi=pct(b, 97.5))])])
LX.to_csv(os.path.join(OUT, 'a_leeward_excess_and_ratios.csv'), index=False, mode='x', encoding='utf-8-sig')
# ---- (b) even-split pentads
pk = lambda ix: (ix.year * 100 + ix.month) * 10 + np.minimum((ix.day - 1) // 5, 5)
es = []
for s in ST:
    d = DF[s]; g = d.pr.groupby(pk(d.index))
    tot = g.sum(); rngp = g.max() - g.min(); m = tot > 0
    es.append(dict(station_uid=s, name=D.sm.loc[s, 'name'], leeward=bool(LEE[ST.index(s)]), n_pentads_wet=int(m.sum()), frac_even_split=float((rngp[m] < 1e-3).mean()),
                   frac_even_split_JJAS=float((rngp[m & (tot.index // 10 % 100).isin([6, 7, 8, 9])] < 1e-3).mean())))
ES = pd.DataFrame(es); ES.to_csv(os.path.join(OUT, 'b_even_split_pentads.csv'), index=False, mode='x', encoding='utf-8-sig')
# ---- (c) close gauge pairs
def km(a, b):
    la1, lo1, la2, lo2 = map(np.radians, (D.sm.loc[a, 'lat'], D.sm.loc[a, 'lon'], D.sm.loc[b, 'lat'], D.sm.loc[b, 'lon']))
    h = np.sin((la2 - la1) / 2) ** 2 + np.cos(la1) * np.cos(la2) * np.sin((lo2 - lo1) / 2) ** 2; return 12742 * np.arcsin(np.sqrt(h))
pr_rows = []
for a, b in itertools.combinations(ST, 2):
    dkm = km(a, b)
    if dkm > 5: continue
    j = pd.concat([DF[a].obs.rename('a'), DF[b].obs.rename('b'), DF[a].pr.rename('ca'), DF[b].pr.rename('cb')], axis=1).dropna()
    mean_ab = (j.a + j.b) / 2; cm = (j.ca + j.cb) / 2
    f = lambda v: float((v >= 1).mean())
    pr_rows.append(dict(gauge_a=D.sm.loc[a, 'name'], gauge_b=D.sm.loc[b, 'name'], km=round(dkm, 2), same_cell=D.cell_rc(a) == D.cell_rc(b), n_days=len(j), wetfreq_a=f(j.a), wetfreq_b=f(j.b), wetfreq_pair_mean=f(mean_ab),
                        wetfreq_chirps_pair_cells_mean=f(cm), ratio_pairmean_to_single_mean=f(mean_ab) / ((f(j.a) + f(j.b)) / 2), ratio_chirps_to_pairmean=f(cm) / f(mean_ab), ratio_chirps_to_single_mean=f(cm) / ((f(j.a) + f(j.b)) / 2)))
PR = pd.DataFrame(pr_rows); PR.to_csv(os.path.join(OUT, 'c_close_pairs_wetday_area_test.csv'), index=False, mode='x', encoding='utf-8-sig')
# ---- (d) JJAS daily r + categorical medians
jr = []
for s in ST:
    d = DF[s]; m = d.index.month.isin([6, 7, 8, 9]); jr.append(dict(station_uid=s, daily_r_all=L.pearson(d.obs, d.pr), daily_r_JJAS=L.pearson(d.obs[m], d.pr[m]), daily_r_DJF_MAM=L.pearson(d.obs[~m], d.pr[~m])))
JR = pd.DataFrame(jr); JR.to_csv(os.path.join(OUT, 'd_seasonal_daily_r.csv'), index=False, mode='x', encoding='utf-8-sig')
json.dump(dict(script='r40_slopes_and_gauge_pairs.py', status='post hoc', B=B, seed=20261223), open(os.path.join(OUT, 'run_record.json'), 'x'), indent=1)
pd.set_option('display.width', 250)
print(F.round(3).to_string()); print(LX.round(3).to_string())
print('even split: median frac', ES.frac_even_split.median().round(3), 'JJAS', ES.frac_even_split_JJAS.median().round(3), 'leeward median', ES[ES.leeward].frac_even_split.median().round(3))
print(PR.round(3).to_string()); print(JR.median(numeric_only=True).round(3).to_dict())
