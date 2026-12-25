# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""R10b: redesigned bootstrap for the precipitation evaluation (primary 16 stations; 17-station sensitivity).
Bootstrap design:
 * Station level: WHOLE-YEAR block bootstrap (B=2000): years of the 2011-2024 record are resampled with replacement; every metric is recomputed from the resampled years
   (monthly climatology for the anomaly metric is RECOMPUTED inside each resample; period inclusion rules are kept; annual metrics use resampled annual totals).
   Whole years preserve within-year seasonal and daily dependence; between-year dependence is assumed weak (cannot be tested with 14 years).
 * Aggregate (median across stations): the SAME resampled years are applied to all stations in a replicate (preserves spatial dependence between neighbouring stations),
   (a) years only, (b) stations only (resampling of stations with replacement, point estimates fixed), (c) both (years shared, then stations resampled). 95 % percentile intervals.
 * Sensitivity for daily metrics: stationary bootstrap (Politis and Romano 1994; mean block 30 d) on the calendar day index, shared across stations (B=1000).
 * Annual r with n<=14 years: intervals reported but flagged as not robust.
Vectorised weighted statistics; seed 20261208. Usage: python -I r10b_bootstrap_v2.py <new_output_folder>"""
import sys, os, json, math, datetime
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import eval_lib as L, precip_data as D
OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False)
SEED = 20261208; B = 2000; BS = 1000; MB = 30; rng = np.random.default_rng(SEED); YEARS = np.arange(D.Y0, D.Y1 + 1); NY = len(YEARS)
MET = ['daily_r', 'daily_kge', 'daily_rel_bias_pct', 'monthly_r', 'monthly_kge', 'monthly_rel_bias_pct', 'monthly_anom_r', 'annual_rel_bias_pct', 'annual_r', 'sea_r_DJF', 'sea_r_MAM', 'sea_r_JJAS', 'sea_r_ON']


def wst(o, p, W):
    sw = W.sum(1); sw = np.where(sw > 0, sw, np.nan); mo = (W @ o) / sw; mp = (W @ p) / sw
    vo = (W @ (o * o)) / sw - mo ** 2; vp = (W @ (p * p)) / sw - mp ** 2; cv = (W @ (o * p)) / sw - mo * mp
    with np.errstate(all='ignore'):
        r = cv / np.sqrt(vo * vp); a = np.sqrt(vp / vo); b = mp / mo; k = 1 - np.sqrt((r - 1) ** 2 + (a - 1) ** 2 + (b - 1) ** 2); rb = 100 * (mp - mo) / mo
    return r, k, rb


def anom_r(mo, mp, cm, Wr):
    ind = np.eye(12)[cm - 1]; sw = Wr @ ind; so = (Wr * mo) @ ind; sp = (Wr * mp) @ ind
    with np.errstate(all='ignore'):
        mo_c = np.nan_to_num(so / sw); mp_c = np.nan_to_num(sp / sw)
    ao = mo[None, :] - mo_c[:, cm - 1]; ap = mp[None, :] - mp_c[:, cm - 1]
    with np.errstate(all='ignore'):
        return (Wr * ao * ap).sum(1) / np.sqrt((Wr * ao * ao).sum(1) * (Wr * ap * ap).sum(1))


def prep(s):
    df = D.build(s, mask='ALL'); o, p = df.obs.values, df.pr.values; y, m, mo, mp = L.monthly_valid_table(df.index.values, o, p); ya, ao, ap = L.annual_table(df.index.values, o, p)
    yrs = df.index.year.values; cal = pd.DatetimeIndex(pd.date_range(f'{D.Y0}-01-01', f'{D.Y1}-12-31')); pos = cal.get_indexer(df.index)
    sea_rows = {}
    sy = np.where(df.index.month == 12, df.index.year + 1, df.index.year); g = df.groupby([sy, df.season]).agg(n=('obs', 'size'), o=('obs', 'sum'), p=('pr', 'sum')); dd = {'DJF': 90, 'MAM': 92, 'JJAS': 122, 'ON': 61}
    for sea in dd:
        gg = g[[k[1] == sea and n_ >= 0.9 * dd[sea] for n_, k in zip(g.n.values, g.index)]]; sea_rows[sea] = (np.array([k[0] for k in gg.index]), gg.o.values, gg.p.values)
    return dict(o=o, p=p, yrs=yrs, pos=pos, y=y, m=m, mo=mo, mp=mp, ya=ya, ao=ao, ap=ap, sea=sea_rows, cal=cal)


def idx_year(y): return np.searchsorted(YEARS, y)


def point(d):
    out = {}; W = np.ones((1, len(d['o']))); r, k, rb = wst(d['o'], d['p'], W); out.update(daily_r=r[0], daily_kge=k[0], daily_rel_bias_pct=rb[0])
    r, k, rb = wst(d['mo'], d['mp'], np.ones((1, len(d['mo'])))); out.update(monthly_r=r[0], monthly_kge=k[0], monthly_rel_bias_pct=rb[0], monthly_anom_r=anom_r(d['mo'], d['mp'], d['m'], np.ones((1, len(d['mo']))))[0])
    r, k, rb = wst(d['ao'], d['ap'], np.ones((1, len(d['ao'])))); out.update(annual_r=r[0], annual_rel_bias_pct=rb[0])
    for sea, (yy, so, sp) in d['sea'].items(): out[f'sea_r_{sea}'] = wst(so, sp, np.ones((1, len(so))))[0][0]
    return out


def boot_years(d, Wy):
    """Wy: (B, NY) year counts. returns dict metric -> (B,) array."""
    out = {}; ydi = idx_year(d['yrs']); n = len(d['o'])
    # daily via per-year sufficient statistics
    o, p = d['o'], d['p']; M = np.zeros((NY, 6))
    for k in range(NY):
        s = ydi == k
        if s.any(): M[k] = [s.sum(), o[s].sum(), p[s].sum(), (o[s] ** 2).sum(), (p[s] ** 2).sum(), (o[s] * p[s]).sum()]
    S = Wy @ M; sw = S[:, 0]
    with np.errstate(all='ignore'):
        mo, mp = S[:, 1] / sw, S[:, 2] / sw; vo = S[:, 3] / sw - mo ** 2; vp = S[:, 4] / sw - mp ** 2; cv = S[:, 5] / sw - mo * mp; r = cv / np.sqrt(vo * vp); a = np.sqrt(vp / vo); b = mp / mo
        out['daily_r'] = r; out['daily_kge'] = 1 - np.sqrt((r - 1) ** 2 + (a - 1) ** 2 + (b - 1) ** 2); out['daily_rel_bias_pct'] = 100 * (mp - mo) / mo
    Wr = Wy[:, idx_year(d['y'])]; r, k, rb = wst(d['mo'], d['mp'], Wr); out.update(monthly_r=r, monthly_kge=k, monthly_rel_bias_pct=rb, monthly_anom_r=anom_r(d['mo'], d['mp'], d['m'], Wr))
    Wa = Wy[:, idx_year(d['ya'])]; r, k, rb = wst(d['ao'], d['ap'], Wa); out.update(annual_r=r, annual_rel_bias_pct=rb)
    for sea, (yy, so, sp) in d['sea'].items():
        if len(yy) >= 5:
            # season-year labels: DJF of year Y (Dec of Y-1) -> use the season-year as the resampling unit via the nearest data year
            Ws = Wy[:, np.clip(idx_year(yy), 0, NY - 1)]; out[f'sea_r_{sea}'] = wst(so, sp, Ws)[0]
        else: out[f'sea_r_{sea}'] = np.full(Wy.shape[0], np.nan)
    return out


def stationary_W(ndays):
    W = np.zeros((BS, ndays))
    for b in range(BS): W[b] = np.bincount(L.stationary_bootstrap_index(ndays, MB, rng), minlength=ndays)
    return W


# resampled year counts shared by all stations
Wy = np.zeros((B, NY))
for b in range(B): Wy[b] = np.bincount(rng.integers(0, NY, NY), minlength=NY)
data = {s: prep(s) for s in D.S17}; PT = {s: point(data[s]) for s in D.S17}; BO = {s: boot_years(data[s], Wy) for s in D.S17}
rows = []
for s in D.S17:
    for mt in MET:
        v = BO[s][mt]; v = v[np.isfinite(v)]; rows.append(dict(station_uid=s, name=D.sm.loc[s, 'name'], in_primary16=s in D.S16, metric=mt, point=PT[s][mt], p2_5=np.percentile(v, 2.5) if len(v) > 100 else np.nan, p97_5=np.percentile(v, 97.5) if len(v) > 100 else np.nan, n_valid_replicates=len(v),
                                                       n_complete_years_annual=len(data[s]['ya']), flag='annual/season-total r from <=14 years: interval very wide; NOT a robust skill estimate' if mt in ('annual_r',) or mt.startswith('sea_r') else ''))
pd.DataFrame(rows).to_csv(os.path.join(OUT, 'station_level_year_block_bootstrap.csv'), index=False, mode='x', encoding='utf-8-sig')
# aggregate
agg = []
for setname, st in (('PRIMARY_16', D.S16), ('SENS_17', D.S17)):
    for mt in MET:
        M_ = np.column_stack([BO[s][mt] for s in st]); pt = np.nanmedian([PT[s][mt] for s in st])
        a = np.nanmedian(M_, axis=1)                                     # (a) shared years, stations fixed
        pts = np.array([PT[s][mt] for s in st]); bst = np.array([np.nanmedian(pts[rng.integers(0, len(st), len(st))]) for _ in range(B)])  # (b) stations only
        c = np.array([np.nanmedian(M_[b, rng.integers(0, len(st), len(st))]) for b in range(B)])   # (c) years shared then stations resampled
        agg.append(dict(station_set=setname, metric=mt, median_of_stations=pt, a_years_only_p2_5=np.nanpercentile(a, 2.5), a_years_only_p97_5=np.nanpercentile(a, 97.5), b_stations_only_p2_5=np.nanpercentile(bst, 2.5), b_stations_only_p97_5=np.nanpercentile(bst, 97.5),
                        c_both_p2_5=np.nanpercentile(c, 2.5), c_both_p97_5=np.nanpercentile(c, 97.5)))
pd.DataFrame(agg).to_csv(os.path.join(OUT, 'aggregate_median_bootstrap.csv'), index=False, mode='x', encoding='utf-8-sig')
# stationary bootstrap (daily metrics) shared across stations
cal = pd.date_range(f'{D.Y0}-01-01', f'{D.Y1}-12-31'); nd = len(cal); Ws = stationary_W(nd); stn = {}
for s in D.S17:
    d = data[s]; o = np.zeros(nd); p = np.zeros(nd); v = np.zeros(nd); o[d['pos']] = d['o']; p[d['pos']] = d['p']; v[d['pos']] = 1; Wv = Ws * v[None, :]; r, k, rb = wst(o, p, Wv); stn[s] = dict(daily_r=r, daily_kge=k, daily_rel_bias_pct=rb)
sb = []
for s in D.S17:
    for mt in ('daily_r', 'daily_kge', 'daily_rel_bias_pct'):
        v = stn[s][mt]; v = v[np.isfinite(v)]; yb = BO[s][mt]; yb = yb[np.isfinite(yb)]
        sb.append(dict(station_uid=s, name=D.sm.loc[s, 'name'], metric=mt, point=PT[s][mt], stationary_p2_5=np.percentile(v, 2.5), stationary_p97_5=np.percentile(v, 97.5), yearblock_p2_5=np.percentile(yb, 2.5), yearblock_p97_5=np.percentile(yb, 97.5)))
SB = pd.DataFrame(sb); SB['width_ratio_stationary_over_yearblock'] = (SB.stationary_p97_5 - SB.stationary_p2_5) / (SB.yearblock_p97_5 - SB.yearblock_p2_5); SB.to_csv(os.path.join(OUT, 'daily_metrics_stationary_vs_yearblock.csv'), index=False, mode='x', encoding='utf-8-sig')
sa = []
for setname, st in (('PRIMARY_16', D.S16), ('SENS_17', D.S17)):
    for mt in ('daily_r', 'daily_kge', 'daily_rel_bias_pct'):
        a = np.nanmedian(np.column_stack([stn[s][mt] for s in st]), axis=1); sa.append(dict(station_set=setname, metric=mt, median_of_stations=np.nanmedian([PT[s][mt] for s in st]), stationary_shared_p2_5=np.nanpercentile(a, 2.5), stationary_shared_p97_5=np.nanpercentile(a, 97.5)))
pd.DataFrame(sa).to_csv(os.path.join(OUT, 'aggregate_daily_stationary_bootstrap.csv'), index=False, mode='x', encoding='utf-8-sig')
json.dump(dict(script='r10b_bootstrap_v2.py', run_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(), seed=SEED, B_year_block=B, B_stationary=BS, mean_block_days=MB, years=[D.Y0, D.Y1]), open(os.path.join(OUT, 'run_record.json'), 'x'), indent=1)
print('ok')
