# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""R57: parts (a) and (e) of r40 rerun with 50,000 instead of 2,000 bootstrap resamples (all else unchanged, same seed).
Reason: with 10 trans-Himalayan gauges the resampled median takes few distinct values and 2,000 draws did not fix the upper 97.5 percentile
(1.79 in r40; 1.94 in repeated runs with 60,000 draws). Replaces the r40 intervals in the paper. Usage: python -I r29_run_expanded.py r57_bootstrap_more_resamples.py <new_output_folder>"""
import sys, os, json, itertools
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import precip_data as D, eval_lib as L
OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False)
YEARS = np.arange(D.Y0, D.Y1 + 1); NY = len(YEARS); B = 50000; rng = np.random.default_rng(20261223)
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
json.dump(dict(script='r57_bootstrap_more_resamples.py', status='numerical refinement of r40', B=B, seed=20261223), open(os.path.join(OUT, 'run_record.json'), 'x'), indent=1)
print(F.round(3).to_string()); print(LX.round(3).to_string())
