# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""R11: unit tests of eval_lib (metric definitions, contingency conventions, threshold handling, monthly-anomaly calculation, missing-month treatment, pairing/lag). Prints PASS/FAIL per test and writes a log
to the given new file. Usage: python -I r11_metric_unit_tests.py <new_log_file>"""
import sys, os, math
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import eval_lib as L
log = []; fails = 0


def check(name, cond, detail=''):
    global fails
    log.append(f"{'PASS' if cond else 'FAIL'}  {name}  {detail}"); fails += (not cond)


def close(a, b, tol=1e-9): return abs(a - b) <= tol
# --- continuous
o = np.array([1., 2., 3., 4., 5.]); k = L.kge_parts(o, o); check('KGE perfect = 1', close(k['kge'], 1) and close(k['r'], 1) and close(k['alpha'], 1) and close(k['beta'], 1))
k = L.kge_parts(o, 2 * o); check('KGE for p = 2o: r=1, alpha=2, beta=2, KGE=1-sqrt(2)', close(k['alpha'], 2) and close(k['beta'], 2) and close(k['kge'], 1 - math.sqrt(2)), f"kge={k['kge']:.6f}")
check('relative bias p=2o = +100 %', close(L.rel_bias(o, 2 * o), 100.0)); check('relative bias p=0.5o = -50 %', close(L.rel_bias(o, 0.5 * o), -50.0))
check('relative bias undefined for zero obs mean', np.isnan(L.rel_bias(np.zeros(5), np.ones(5))))
k = L.kge_parts(o, o + 10); check('additive offset: r=1, alpha=1, beta=(3+10)/3', close(k['beta'], 13 / 3) and close(k['alpha'], 1))
# --- contingency, hand-computed example a=40,b=10,c=20,d=130 (n=200)
s = L.cat_scores(40, 10, 20, 130)
check('POD = 40/60', close(s['POD'], 40 / 60)); check('FAR = 10/50', close(s['FAR'], 0.2)); check('CSI = 40/70', close(s['CSI'], 40 / 70)); check('FBI = 50/60', close(s['FBI'], 50 / 60))
hss_ref = 2 * (40 * 130 - 10 * 20) / ((60) * (150) + (50) * (140)); check('HSS 2(ad-bc)/[(a+c)(c+d)+(a+b)(b+d)]', close(s['HSS'], hss_ref), f"{s['HSS']:.6f}")
H = 40 / 60; F = 10 / 140; sedi_ref = (math.log(F) - math.log(H) - math.log(1 - F) + math.log(1 - H)) / (math.log(F) + math.log(H) + math.log(1 - F) + math.log(1 - H)); check('SEDI formula', close(s['SEDI'], sedi_ref), f"{s['SEDI']:.6f}")
check('SEDI undefined (nan) when H=1', np.isnan(L.cat_scores(10, 5, 0, 85)['SEDI'])); check('SEDI undefined when F=0', np.isnan(L.cat_scores(10, 0, 5, 85)['SEDI']))
rng = np.random.default_rng(1); H0 = 0.3; F0 = 0.3; nn = 10000; a = int(H0 * 1000); c = 1000 - a; b = int(F0 * (nn - 1000)); d = (nn - 1000) - b; check('SEDI ~ 0 when H = F (no skill)', abs(L.cat_scores(a, b, c, d)['SEDI']) < 1e-6)
check('SEDI near 1 for near-perfect forecasts', L.cat_scores(999, 1, 1, 8999)['SEDI'] > 0.99)
check('HSS = 1 for perfect, ~0 for random', close(L.cat_scores(50, 0, 0, 150)['HSS'], 1) and abs(L.cat_scores(a, b, c, d)['HSS']) < 1e-3)
# threshold handling: inclusive >=
ot = np.array([0.9, 1.0, 1.1, 0.0]); pt = np.array([1.0, 0.99, 1.0, 1.0]); a_, b_, c_, d_ = L.contingency(ot, pt, 1.0); check('threshold inclusive: obs 1.0 counts as event', (a_, b_, c_, d_) == (1, 2, 1, 0), f'{(a_, b_, c_, d_)}')
# --- monthly anomaly and missing-month treatment
dates = pd.date_range('2011-01-01', '2014-12-31', freq='D'); doy = np.arange(len(dates)); season = 5 + 5 * np.sin(2 * np.pi * (doy - 100) / 365.25)
rngn = np.random.default_rng(7); ya = {2011: 0.0, 2012: 2.0, 2013: -1.0, 2014: 1.0}; shift = np.array([ya[d.year] for d in dates])
o = np.clip(season + shift + 0.2 * rngn.normal(size=len(dates)), 0, None); p = np.clip(season + shift + 0.2 * rngn.normal(size=len(dates)), 0, None)
y, m, ov, pv = L.monthly_valid_table(dates.values, o, p); check('48 complete months retained', len(y) == 48)
pooled = L.pearson(ov, pv); an = L.anomaly_r(y, m, ov, pv); check('pooled monthly r high (shared seasonal cycle)', pooled > 0.95, f'{pooled:.3f}')
check('anomaly r also high when interannual signal is shared', an > 0.8, f'{an:.3f}')
dl = pd.date_range('2000-01-01', '2014-12-31', freq='D'); sl = 5 + 5 * np.sin(2 * np.pi * (np.arange(len(dl)) - 100) / 365.25)
r_ = np.random.default_rng(11); sh_o = dict(zip(range(2000, 2015), r_.normal(0, 1.5, 15))); sh_p = dict(zip(range(2000, 2015), r_.normal(0, 1.5, 15)))  # independent interannual signals
o_i = np.clip(sl + np.array([sh_o[d.year] for d in dl]) + 0.2 * r_.normal(size=len(dl)), 0, None); pi = np.clip(sl + np.array([sh_p[d.year] for d in dl]) + 0.2 * r_.normal(size=len(dl)), 0, None)
y2, m2, ov2, pv2 = L.monthly_valid_table(dl.values, o_i, pi); pooled2 = L.pearson(ov2, pv2); an2 = L.anomaly_r(y2, m2, ov2, pv2); check('seasonal cycle shared but interannual signal independent: pooled high, anomaly low', pooled2 > 0.85 and an2 < 0.5, f'pooled {pooled2:.3f} anomaly {an2:.3f}')
an_l = L.anomaly_r(y2, m2, ov2, pv2, 'loyo'); check('LOYO anomaly variant computed and finite', np.isfinite(an_l), f'{an_l:.3f}')
# missing days: drop 20 % of days in one month -> month excluded; and kept when <10 % missing
keep = np.ones(len(dates), bool); jan = (dates.year == 2012) & (dates.month == 3); idx = np.nonzero(jan)[0]; keep[idx[:7]] = False
y3, m3, o3, p3 = L.monthly_valid_table(dates.values[keep], o[keep], p[keep]); check('month with 7/31 days missing (77 % valid) excluded from both series', len(y3) == 47 and not ((y3 == 2012) & (m3 == 3)).any())
keep = np.ones(len(dates), bool); keep[idx[:3]] = False; y4, m4, o4, p4 = L.monthly_valid_table(dates.values[keep], o[keep], p[keep]); check('month with 3/31 days missing (90.3 % valid) retained; sum is over matched days only', len(y4) == 48 and close(o4[(y4 == 2012) & (m4 == 3)][0], o[jan][3:].sum()))
# annual table
ya_, oa, pa = L.annual_table(dates.values, o, p); check('four complete years', list(ya_) == [2011, 2012, 2013, 2014])
# pairing / lag: product = obs shifted one day
s_o = pd.Series(np.random.default_rng(3).gamma(0.5, 5, 400), index=pd.date_range('2012-01-01', periods=400)); s_p = s_o.shift(-1)  # product day d+1 holds obs of day d? => p(d-1)=o(d)
pair0 = pd.concat([s_o, s_p], axis=1).dropna(); c0 = L.pearson(pair0.iloc[:, 0], pair0.iloc[:, 1]); pl = s_p.copy(); pl.index = pl.index + pd.Timedelta(days=1)  # re-index so that product day d-1 pairs with obs day d? (shifts product back)
pair1 = pd.concat([s_o, s_p.shift(1)], axis=1).dropna(); c1 = L.pearson(pair1.iloc[:, 0], pair1.iloc[:, 1]); check('lag pairing: shifted pairing recovers identity (r=1) while unshifted does not', close(c1, 1.0) and c0 < 0.5, f'unshifted {c0:.3f}, aligned {c1:.3f}')
# stationary bootstrap indices
idx_ = L.stationary_bootstrap_index(1000, 30, np.random.default_rng(2)); runs = np.diff(idx_); frac_consec = np.mean((runs == 1) | (runs == -999)); check('stationary bootstrap: ~1-1/30 of steps continue a block', 0.93 < frac_consec < 0.99, f'{frac_consec:.3f}')
log.append(f'TOTAL FAIL = {fails}')
open(os.path.abspath(sys.argv[1]), 'x', encoding='utf-8').write('\n'.join(log)); print('\n'.join(log))
