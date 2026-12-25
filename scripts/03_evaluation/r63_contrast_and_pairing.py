# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""R63: contrast across the crest and date pairing (post hoc; added after the main results). Read-only inputs, new output folder.
Usage: GX_SET=primary GX_PERIOD=2011-2022 python -I r29_run_expanded.py r63_contrast_and_pairing.py <new_output_folder>"""
import sys, os, json
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import precip_data as D, eval_lib as L
OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False); LOG = {}
def show(k, v): LOG[k] = v; print(k, '->', v, flush=True)
f3 = lambda v: [round(float(x), 3) for x in np.atleast_1d(v)]
YR = np.arange(D.Y0, D.Y1 + 1); NY = len(YR); ST = list(D.S16); NAME = {s: D.sm.loc[s, 'name'] for s in ST}; rng = np.random.default_rng(20261227)
LEE = np.array([D.sm.loc[s, 'district'] in ('Mustang', 'Manang') or D.sm.loc[s, 'index_raw'] in ('806', '833') for s in ST]); assert LEE.sum() == 10
VAL = np.array([('KaliGandaki' if D.sm.loc[s, 'district'] == 'Mustang' else 'Marsyangdi' if D.sm.loc[s, 'district'] == 'Manang' else 'BudhiGandaki') if l else 'windward' for s, l in zip(ST, LEE)])
# ---------- 2. support for masked high values (all 76 gauges as neighbours; CHIRPS not used)
def km(a, b): la, lo = np.radians([D.sm.loc[a, 'lat'], D.sm.loc[b, 'lat']]), np.radians([D.sm.loc[a, 'lon'], D.sm.loc[b, 'lon']]); return 6371 * 2 * np.arcsin(np.sqrt(np.sin((la[1] - la[0]) / 2) ** 2 + np.cos(la[0]) * np.cos(la[1]) * np.sin((lo[1] - lo[0]) / 2) ** 2))
F = D.FLAGS[(D.FLAGS.date.dt.year >= D.Y0) & (D.FLAGS.date.dt.year <= D.Y1) & D.FLAGS.station_uid.isin(ST)].copy(); F['rule'] = F.flag_code.str[:3]; rows = []
for (s, d), g in F.groupby(['station_uid', 'date']):
    v = float(D.OBS[s][d]); best = (0, '', np.nan, None)
    for q in D.ALLS:
        if q == s or km(s, q) > 30: continue
        for e in (-1, 0, 1):
            w = D.OBS[q].get(d + pd.Timedelta(days=e), np.nan)
            if np.isfinite(w) and w > best[0]: best = (float(w), D.sm.loc[q, 'name'], km(s, q), e)
    rows.append(dict(station_uid=s, name=NAME[s], date=d, value_mm=v, rules='+'.join(sorted(g.rule)), lee=bool(LEE[ST.index(s)]), nb_max_mm=best[0], nb_name=best[1], nb_km=best[2], nb_dayoffset=best[3]))
A = pd.DataFrame(rows); A['high'] = A.rules.str.contains('R01|R02'); A['repeat'] = A.rules.str.contains('R03'); A['supported'] = A.high & (A.nb_max_mm >= 100) & ~A.repeat; A.to_csv(os.path.join(OUT, 'flagged_days_support.csv'), index=False)
show('flags by rule set and side', A.groupby(['rules', 'lee']).size().to_dict().__repr__()); show('high values, supported, max', [int(A.high.sum()), int(A.supported.sum()), float(A.value_mm.max())])
for nm, d in (('Lumle', '2017-07-09'), ('Pokhara Airport', '2016-09-18')): show(f'{nm} {d}', A[(A.name == nm) & (abs((A.date - pd.Timestamp(d)).dt.days) <= 1)][['date', 'value_mm', 'rules', 'nb_max_mm', 'nb_name', 'nb_dayoffset', 'supported']].astype(str).values.tolist())
SUP = set(zip(A[A.supported].station_uid, A[A.supported].date)); D.FLAGSET['ADJ'] = D.FLAGSET['ALL'] - SUP
MASKS = {'main': 'ALL', 'none': 'NONE', 'repeats_only': 'R03', 'supported_restored': 'ADJ'}
SAT = np.concatenate([np.load(os.path.join(D.P, '01_Raw_Data', '06_Public_Acquired', 'CHIRPS_v3_daily', 'sat', f'chirps_v3_sat_{y}_basinbox.npz'))['precip_mm_day'].astype(float) for y in YR]); SI = D.IDX[D.IDX.year >= D.Y0]; assert len(SI) == len(SAT)
CELL = {s: D.cell_rc(s) for s in ST}; show('unique CHIRPS cells among 64; among 10', [len(set(CELL.values())), len({CELL[s] for s, l in zip(ST, LEE) if l})]); cc = pd.Series([str(CELL[s]) for s in ST], [NAME[s] for s in ST]); show('shared cells', [list(g.index) for _, g in cc.groupby(cc) if len(g) > 1])
# ---------- annual matrices
def annual(mask, frac=0.9, monsoon=None):
    V, O, C = np.zeros((NY, 64)), np.zeros((NY, 64)), np.zeros((NY, 64)); bias = np.zeros(64)
    for k, s in enumerate(ST):
        df = D.build(s, mask=mask); bias[k] = L.rel_bias(df.obs.values, df.pr.values); g = df.groupby(df.index.year); n = g.size(); js = df[df.index.month.isin([6, 7, 8, 9])]; nj = js.groupby(js.index.year).size()
        for y in n.index:
            if n[y] >= frac * (366 if y % 4 == 0 else 365) and (monsoon is None or nj.get(y, 0) >= monsoon * 122): i = y - D.Y0; V[i, k] = 1; O[i, k], C[i, k] = g.obs.sum()[y], g.pr.sum()[y]
    return V, O, C, bias
def means(V, O, C, w=None):
    W = V if w is None else V * w[:, None]; d = W.sum(0); d = np.where(d > 0, d, np.nan); return (W * O).sum(0) / d, (W * C).sum(0) / d
def stats(o, c, keep=None, wind=None):
    keep = np.ones(64, bool) if keep is None else keep; keep = keep & np.isfinite(o); w, t = keep & ~LEE, keep & LEE; med = np.median; lr = np.log(c / o)
    kg, kc = med(o[w]) / med(o[t]), med(c[w]) / med(c[t]); x, y = np.log(o[keep]), np.log(c[keep]); r = np.corrcoef(x, y)[0, 1]
    return dict(KG=kg, KC=kc, Q=kc / kg, wind=np.exp(med(lr[w])), trans=np.exp(med(lr[t])), OLS=r * y.std() / x.std(), RMA=y.std() / x.std(), n_w=int(w.sum()), n_t=int(t.sum()))
V, O, C, B0 = annual('ALL'); o, c = means(V, O, C); base = stats(o, c); show('base', {k: round(float(v), 3) for k, v in base.items()}); show('medians mm (gauge w,t; CHIRPS w,t)', f3([np.median(o[~LEE]), np.median(o[LEE]), np.median(c[~LEE]), np.median(c[LEE])]))
show('median paired difference mm/yr windward, trans', f3([np.median((c - o)[~LEE]), np.median((c - o)[LEE])]))
NB = 20000; by = []; iw, it = np.where(~LEE)[0], np.where(LEE)[0]
for _ in range(NB):
    a, b = means(V, O, C, np.bincount(rng.integers(0, NY, NY), minlength=NY).astype(float)); m = np.isfinite(a); by.append((np.median(b[m & ~LEE]) / np.median(b[m & LEE])) / (np.median(a[m & ~LEE]) / np.median(a[m & LEE])))
JW, JT = iw[rng.integers(0, 54, (NB, 54))], it[rng.integers(0, 10, (NB, 10))]; M = lambda x, J: np.median(x[J], 1); kg, kc = M(o, JW) / M(o, JT), M(c, JW) / M(c, JT)
P = lambda v: f3(np.nanpercentile(v, [2.5, 97.5])); show('Q interval years; gauges', [P(by), P(kc / kg)]); show('K_G, K_C intervals gauges', [P(kg), P(kc)])
rows = [dict(run='main', **base)]
for s, l in zip(ST, LEE):
    if l: rows.append(dict(run='without ' + NAME[s], **stats(o, c, np.array([q != s for q in ST]))))
for v in ('KaliGandaki', 'Marsyangdi', 'BudhiGandaki'): rows += [dict(run='without valley ' + v, **stats(o, c, VAL != v)), dict(run='only valley ' + v, **stats(o, c, (VAL == v) | ~LEE))]
u = np.zeros(64, bool); seen = set()
oc, c2 = o.copy(), c.copy()
for k, s in enumerate(ST):
    if CELL[s] not in seen: seen.add(CELL[s]); u[k] = True; j = [q for q in range(64) if CELL[ST[q]] == CELL[s]]; oc[k] = o[j].mean(); c2[k] = c[j].mean()
rows.append(dict(run='one value per cell (gauge mean)', **stats(oc, c2, u)))
for nm, mk in MASKS.items():
    if nm != 'main': v_ = annual(mk); rows.append(dict(run='mask ' + nm, **stats(*means(*v_[:3])), bias=float(np.median(v_[3]))))
V2, O2, C2, _ = annual('ALL', 0.95, 0.95); ok = V2.sum(0) >= 5; o2, c22 = means(V2, O2, C2); rows.append(dict(run='stricter years (>=5)', **stats(o2, c22, ok))); show('stricter years lost gauges', [NAME[s] for s, q in zip(ST, ok) if not q]); show('same gauges, main years', {k: round(float(v), 3) for k, v in stats(o, c, ok).items()})
U = pd.read_csv(os.path.join(D.PD, 'evaluation_2011_2022', 'r34_sat_vs_rnl_undercatch', 'A5_undercatch_by_station.csv')).set_index('station_uid'); show('undercatch cols', U.columns.tolist())
allv = V.sum(0) == NY; show('gauges complete in all 12 years, w,t', [int((allv & ~LEE).sum()), int((allv & LEE).sum())])
T = pd.DataFrame(rows); T.to_csv(os.path.join(OUT, 'contrast_runs.csv'), index=False); print(T.round(3).to_string())
yy = []
for i, y in enumerate(YR): a, b = np.where(V[i] > 0, O[i], np.nan), np.where(V[i] > 0, C[i], np.nan); yy.append(dict(year=y, **stats(a, b)))
Y = pd.DataFrame(yy); Y.to_csv(os.path.join(OUT, 'contrast_by_year.csv'), index=False); print(Y.round(2).to_string())
# ---------- 6. reconciliation
R = pd.DataFrame(dict(station_uid=ST, name=[NAME[s] for s in ST], lee=LEE, rel_bias_all_days_pct=B0, ratio_complete_years=c / o, ratio_minus1_pct=100 * (c / o - 1), years=V.sum(0), gauge_mm=o, chirps_mm=c)); R.to_csv(os.path.join(OUT, 'bias_reconciliation.csv'), index=False)
q = lambda v: f3(np.percentile(v, [0, 25, 50, 75, 100])); show('all-day bias % quantiles', q(B0)); show('complete-year ratio-1 % quantiles', q(100 * (c / o - 1))); show('largest gap', R.assign(g=(R.rel_bias_all_days_pct - R.ratio_minus1_pct).abs()).nlargest(3, 'g')[['name', 'rel_bias_all_days_pct', 'ratio_minus1_pct']].round(1).values.tolist())
# ---------- 3. pairing, and heavy days by mask
def day(mask):
    out = []; subs = []
    for s in ST:
        df = D.build(s, mask=mask); r, cc_ = D.cell_rc(s); X = pd.DataFrame(dict(o=df.obs, rnl0=df.pr)); full = pd.Series(D.CUBE[:, r, cc_], D.IDX); sat = pd.Series(SAT[:, r, cc_], SI)
        X['rnl1'] = full.shift(1).reindex(X.index); X['sat0'] = sat.reindex(X.index); X['sat1'] = sat.shift(1).reindex(X.index); X = X.dropna(); js = X.index.month.isin([6, 7, 8, 9]); w = X.o[X.o >= 1]; p95 = np.percentile(w, 95); d = dict(name=NAME[s], n=len(X), sub1_obs=X.o[X.o < 1].sum() / X.o.sum(), sub1_rnl=X.rnl0[X.rnl0 < 1].sum() / X.rnl0.sum())
        for k in ('rnl0', 'rnl1', 'sat0', 'sat1'): t = L.contingency(X.o.values, X[k].values, p95); d.update({k + '_r': L.pearson(X.o, X[k]), k + '_rJ': L.pearson(X.o[js], X[k][js]), k + '_kge': L.kge_parts(X.o, X[k])['kge'], k + '_FR': (X[k] >= 1).sum() / (X.o >= 1).sum(), k + '_POD': t[0] / (t[0] + t[2]), k + '_prec': t[0] / (t[0] + t[1]) if t[0] + t[1] else np.nan, k + '_evr': (t[0] + t[1]) / (t[0] + t[2])})
        out.append(d); subs.append((X.index.year.values - D.Y0, X.index.month.isin([6, 7, 8, 9]), X[['o', 'rnl0', 'rnl1', 'sat0', 'sat1']].values))
    return pd.DataFrame(out), subs
RES = {}
for nm, mk in MASKS.items():
    T_, sb = day(mk); RES[nm] = T_
    if nm == 'main': SB = sb; T_.to_csv(os.path.join(OUT, 'pairing_by_station.csv'), index=False)
    print('mask', nm); print(pd.DataFrame({k: T_[[f'{k}_{m}' for m in ('r', 'rJ', 'kge', 'FR', 'POD', 'prec', 'evr')]].median().values for k in ('rnl0', 'rnl1', 'sat0', 'sat1')}, index=['r', 'r_JJAS', 'KGE', 'wetday ratio', 'POD95', 'precision95', 'event ratio95']).round(3).to_string())
T_ = RES['main']; show('sub-1mm share % gauge/CHIRPS windward', f3(100 * T_[~LEE][['sub1_obs', 'sub1_rnl']].median())); show('sub-1mm share % gauge/CHIRPS trans', f3(100 * T_[LEE][['sub1_obs', 'sub1_rnl']].median()))
# year bootstrap of r from yearly sums
def suff(js):
    Z = np.zeros((64, NY, 5, 5)); m = np.zeros((64, NY, 5)); n = np.zeros((64, NY))
    for k, (y, j, x) in enumerate(SB):
        for i in range(NY): q_ = x[(y == i) & (j if js else True)]; Z[k, i] = q_.T @ q_; m[k, i] = q_.sum(0); n[k, i] = len(q_)
    return Z, m, n
for js in (False, True):
    Z, m, n = suff(js); W = np.vstack([np.ones(NY)] + [np.bincount(rng.integers(0, NY, NY), minlength=NY) for _ in range(2000)]); NN = W @ n.T; MM = np.einsum('bi,kij->bkj', W, m) / NN[..., None]; ZZ = np.einsum('bi,kijl->bkjl', W, Z) / NN[..., None, None]
    cv = ZZ[..., 0, 1:] - MM[..., :1] * MM[..., 1:]; vr = np.einsum('bkjj->bkj', ZZ) - MM ** 2; r_ = cv / np.sqrt(vr[..., :1] * vr[..., 1:]); md = np.nanmedian(r_, 1)
    for i, k in enumerate(('rnl0', 'rnl1', 'sat0', 'sat1')): show(f'r {"JJAS" if js else "all"} {k}', f3([md[0, i], *np.nanpercentile(md[1:, i], [2.5, 97.5])]))
    for a, b, lab in ((1, 0, 'rnl shifted-same'), (3, 2, 'sat shifted-same'), (3, 1, 'sat-rnl shifted'), (2, 0, 'sat-rnl same')): dd = np.nanmedian(r_[..., a] - r_[..., b], 1); show(f'paired {lab} {"JJAS" if js else "all"}', f3([dd[0], *np.nanpercentile(dd[1:], [2.5, 97.5])]) + [int((r_[0, :, a] > r_[0, :, b]).sum())])
json.dump(LOG, open(os.path.join(OUT, 'run_record.json'), 'x'), indent=1, default=str)