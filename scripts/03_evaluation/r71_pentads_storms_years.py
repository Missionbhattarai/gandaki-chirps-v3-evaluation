# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""R71: complete pentads, storm screen in the daily scores and yearly membership (added after the main results). Read-only inputs, new output folder.
A complete native pentads; B storm screen carried to daily scores; C yearly membership; D absolute gap; E wet-day band counts.
Usage: GX_SET=primary GX_PERIOD=2011-2022 python -I r29_run_expanded.py r71_pentads_storms_years.py <new_output_folder>"""
import sys, os, json
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import precip_data as D, eval_lib as L
OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False); LOG = {}
def show(k, v): LOG[k] = v; print(k, '->', v, flush=True)
f3 = lambda v: [round(float(x), 3) for x in np.atleast_1d(v)]
YR = np.arange(D.Y0, D.Y1 + 1); NY = len(YR); ST = list(D.S16); NAME = [D.sm.loc[s, 'name'] for s in ST]; rng = np.random.default_rng(20261228)
LEE = np.array([D.sm.loc[s, 'district'] in ('Mustang', 'Manang') or D.sm.loc[s, 'index_raw'] in ('806', '833') for s in ST]); assert LEE.sum() == 10
E = os.path.join(D.PD, 'evaluation_2011_2022'); X1 = os.path.join(D.PD, 'contrast_checks', 'r63')
F = pd.read_csv(os.path.join(X1, 'flagged_days_support.csv'), parse_dates=['date']); SUP = set(zip(F[F.supported].station_uid, F[F.supported].date)); D.FLAGSET['ADJ'] = D.FLAGSET['ALL'] - SUP
show('flagged station-days, high, repeat only, supported, gauges', [len(F), int(F.high.sum()), int((~F.high).sum()), len(SUP), int(F.station_uid.nunique())])
SAT = np.concatenate([np.load(os.path.join(D.P, '01_Raw_Data', '06_Public_Acquired', 'CHIRPS_v3_daily', 'sat', f'chirps_v3_sat_{y}_basinbox.npz'))['precip_mm_day'].astype(float) for y in YR]); SI = D.IDX[D.IDX.year >= D.Y0]; SI = SI[SI.year <= D.Y1]; assert len(SI) == len(SAT)
pk = lambda ix: (ix.year * 100 + ix.month) * 10 + np.minimum((ix.day - 1) // 5, 5)
size = pd.Series(1, SI).groupby(pk(SI)).size(); show('calendar pentads and lengths', [len(size), size.value_counts().sort_index().to_dict()])
# ---------- A
rows, mm = [], []
for s, l in zip(ST, LEE):
    df = D.build(s, mask='ALL'); r, c = D.cell_rc(s); df['ps'] = pd.Series(SAT[:, r, c], SI).reindex(df.index); g = df.groupby(pk(df.index)); a = g.agg(n=('obs', 'size'), o=('obs', 'sum'), p=('pr', 'sum'), q=('ps', 'sum'), wo=('obs', lambda v: (v >= 1).sum()), wp=('pr', lambda v: (v >= 1).sum()), wq=('ps', lambda v: (v >= 1).sum()), mo=('obs', 'max'), mp=('pr', 'max'), mq=('ps', 'max')); a['full'] = size.reindex(a.index)
    b = a[a.n == a.full]; rows.append(dict(name=D.sm.loc[s, 'name'], lee=l, n_complete=len(b), r_complete=L.pearson(b.o, b.p), r_complete_sat=L.pearson(b.o, b.q), max_total_diff=float((b.p - b.q).abs().max()), FR_rnl=b.wp.sum() / b.wo.sum(), FR_sat=b.wq.sum() / b.wo.sum()))
    m = b[(b.o >= 5) & (b.p >= 5) & (b.p / b.o).between(0.8, 1.25)]
    for lab, u in (('all lengths', m), ('five days', m[m.n == 5])): mm.append(dict(sel=lab, name=D.sm.loc[s, 'name'], n=len(u), wo=u.wo.mean(), wp=u.wp.mean(), wq=u.wq.mean(), so=(u.mo / u.o).mean(), sp=(u.mp / u.p).mean(), sq=(u.mq / u.q).mean(), fo=(u.wo / u.n).mean(), fp=(u.wp / u.n).mean(), fq=(u.wq / u.n).mean()))
A = pd.DataFrame(rows); A.to_csv(os.path.join(OUT, 'A_complete_pentads.csv'), index=False); show('median complete pentads per gauge, r rnl, r sat, FR rnl, FR sat, max rnl-sat total difference', [A.n_complete.median(), *f3(A[['r_complete', 'r_complete_sat', 'FR_rnl', 'FR_sat']].median()), float(A.max_total_diff.max())])
M = pd.DataFrame(mm); M.to_csv(os.path.join(OUT, 'A_matched_pentads.csv'), index=False)
for lab, u in M.groupby('sel'): show('matched ' + lab, dict(pairs=int(u.n.sum()), gauges=int((u.n > 0).sum()), min_n=int(u.n.min()), **{k: round(float(u[k].median()), 3) for k in ('wo', 'wp', 'wq', 'so', 'sp', 'sq', 'fo', 'fp', 'fq')}))
# ---------- B
P95 = {}; out = []
for nm, mk in (('screened', 'ALL'), ('restored', 'ADJ'), ('no exclusions', 'NONE')):
    for s in ST:
        df = D.build(s, mask=mk); r, c = D.cell_rc(s); full = pd.Series(D.CUBE[:, r, c], D.IDX); sat = pd.Series(SAT[:, r, c], SI)
        X = pd.DataFrame(dict(o=df.obs, rnl0=df.pr, rnl1=full.shift(1).reindex(df.index), sat0=sat.reindex(df.index), sat1=sat.shift(1).reindex(df.index))).dropna(); js = X.index.month.isin([6, 7, 8, 9]); p = np.percentile(X.o[X.o >= 1], 95)
        if nm == 'screened': P95[s] = p
        for th, v in (('own threshold', p), ('screened threshold', P95[s])):
            for k in ('rnl0', 'rnl1', 'sat0', 'sat1'):
                t = L.contingency(X.o.values, X[k].values, v); out.append(dict(screen=nm, threshold=th, product=k, name=D.sm.loc[s, 'name'], n=len(X), events=t[0] + t[2], ratio=(t[0] + t[1]) / (t[0] + t[2]), detected=t[0] / (t[0] + t[2]), precision=t[0] / (t[0] + t[1]) if t[0] + t[1] else np.nan, r=L.pearson(X.o, X[k]), rJ=L.pearson(X.o[js], X[k][js]), FR=(X[k] >= 1).sum() / (X.o >= 1).sum()))
B = pd.DataFrame(out); B.to_csv(os.path.join(OUT, 'B_storm_screen_daily_by_station.csv'), index=False); G = B.groupby(['screen', 'threshold', 'product'])[['ratio', 'detected', 'precision', 'r', 'rJ', 'FR']].median(); G['events_total'] = B.groupby(['screen', 'threshold', 'product']).events.sum(); G.to_csv(os.path.join(OUT, 'B_storm_screen_daily.csv')); print(G.round(3).to_string())
# ---------- C, D
V, O, C = np.zeros((NY, 64)), np.zeros((NY, 64)), np.zeros((NY, 64))
for k, s in enumerate(ST):
    df = D.build(s, mask='ALL')
    for y, a, b in zip(*L.annual_table(df.index.values.astype('datetime64[D]'), df.obs.values, df.pr.values)): V[y - D.Y0, k], O[y - D.Y0, k], C[y - D.Y0, k] = 1, a, b
def st(w, keep):
    W = V * w[:, None]; d = W.sum(0); k = keep & (d > 0); d = np.where(d > 0, d, 1); o, c = (W * O).sum(0) / d, (W * C).sum(0) / d; a, t = k & ~LEE, k & LEE; m = np.median
    return dict(KG=m(o[a]) / m(o[t]), KC=m(c[a]) / m(c[t]), Q=m(c[a]) / m(c[t]) / (m(o[a]) / m(o[t])), ratio_t=np.exp(m(np.log(c[t] / o[t]))), ratio_w=np.exp(m(np.log(c[a] / o[a]))), gapG=m(o[a]) - m(o[t]), gapC=m(c[a]) - m(c[t]), n_w=int(a.sum()), n_t=int(t.sum()))
one = np.ones(NY); al = np.ones(64, bool); base = st(one, al); show('base', {k: round(float(v), 3) for k, v in base.items()})
bs = [st(np.bincount(rng.integers(0, NY, NY), minlength=NY).astype(float), al) for _ in range(20000)]; q = lambda v: f3(np.percentile(v, [2.5, 97.5])); show('gap gauge, CHIRPS, CHIRPS-gauge, ratio of gaps: year intervals', [q([b['gapG'] for b in bs]), q([b['gapC'] for b in bs]), q([b['gapC'] - b['gapG'] for b in bs]), q([b['gapC'] / b['gapG'] for b in bs])])
iw, it = np.where(~LEE)[0], np.where(LEE)[0]; o, c = (V * O).sum(0) / V.sum(0), (V * C).sum(0) / V.sum(0); JW, JT = iw[rng.integers(0, 54, (20000, 54))], it[rng.integers(0, 10, (20000, 10))]; gp = lambda x: np.median(x[JW], 1) - np.median(x[JT], 1); show('gap difference, gauge resampling', q(gp(c) - gp(o)))
yr = []; before = (YR <= 2020).astype(float)
for i, y in enumerate(YR):
    w = np.zeros(NY); w[i] = 1; yr.append(dict(year=y, members='all available', **st(w, al)))
    if y >= 2021: k = V[i] > 0; yr.append(dict(year=y, members='same gauges, 2011-2020 mean', **st(before, k)))
full = V.sum(0) == NY
for i, y in enumerate(YR): w = np.zeros(NY); w[i] = 1; yr.append(dict(year=y, members='complete gauges (3 trans)', **st(w, full)))
both = (V[-2] > 0) & (V[-1] > 0)
for nm, w in (('2011-2020', before), ('2021-2022', 1 - before)): yr.append(dict(year=nm, members='gauges valid in 2021 and 2022', **st(w, both)))
for j in it: w = 1 - before
Y = pd.DataFrame(yr); Y.to_csv(os.path.join(OUT, 'C_yearly_membership.csv'), index=False); print(Y.round(2).to_string()); show('trans members 2021; 2022', [[NAME[j] for j in it if V[-2, j]], [NAME[j] for j in it if V[-1, j]]])
# ---------- E
P = pd.read_csv(os.path.join(E, 'r34_sat_vs_rnl_undercatch', 'A5_D1_rnl_vs_sat_by_station.csv')); P = P[P.threshold_mm == 1]; pr = P.FR_rnl * P.IR_rnl; l = P.leeward.astype(bool); show('wet-day total within factor 1.2, windward trans; within 0.8-1.2', [int((pr.between(1 / 1.2, 1.2) & ~l).sum()), int((pr.between(1 / 1.2, 1.2) & l).sum()), int((pr.between(.8, 1.2) & ~l).sum()), int((pr.between(.8, 1.2) & l).sum())])
json.dump(LOG, open(os.path.join(OUT, 'run_record.json'), 'x'), indent=1, default=str)