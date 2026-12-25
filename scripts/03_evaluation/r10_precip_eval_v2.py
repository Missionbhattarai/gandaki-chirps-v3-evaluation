# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""R10: precipitation evaluation v2 (CHIRPS v3 rnl vs QC-screened DHM daily rainfall).
PRIMARY = 16 IN_BASIN stations; SENSITIVITY = 17 stations (adds Tansen, NEAR_BOUNDARY). Includes post-hoc deseasonalised metrics (added after initial specification).
Sections: core metrics (all variants), categorical, summaries by station set, anomaly documentation + independent re-implementation, annual n-years, leave-one-station-out, cell-edge sensitivity,
QC-flag influence (masked vs unmasked preserved), elevation descriptive associations with confounding, gauge-support tables. Bootstrap is in r10b. All inputs read-only; new folder only.
Usage: python -I r10_precip_eval_v2.py <new_output_folder>"""
import sys, os, json, math, datetime
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy.stats import spearmanr
import eval_lib as L
import precip_data as D
OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False)
FS = D.FLAGSET; FS['R01R02'] = FS.get('R01', set()) | FS.get('R02', set())
NAME = lambda s: D.sm.loc[s, 'name']
KEYM = ['daily_r', 'daily_kge', 'daily_rel_bias_pct', '3day_r', 'monthly_rel_bias_pct', 'monthly_r', 'monthly_kge', 'monthly_anom_r', 'annual_rel_bias_pct', 'annual_r']


def mrow(o, p, min_n=10):
    o = np.asarray(o, float); p = np.asarray(p, float); n = len(o); d = dict(n=n)
    if n < min_n: return d
    k = L.kge_parts(o, p); e = p - o; ok = o.std() > 0 and p.std() > 0
    d.update(obs_mean=o.mean(), prod_mean=p.mean(), bias=e.mean(), rel_bias_pct=L.rel_bias(o, p), mae=np.abs(e).mean(), rmse=math.sqrt((e ** 2).mean()), r=k['r'], rho=spearmanr(o, p)[0] if ok else np.nan, alpha=k['alpha'], beta=k['beta'], kge=k['kge'])
    return d


def scales(df):
    o, p = df.obs.values, df.pr.values; out = {'daily': (o, p, None)}
    blk = ((df.index.dayofyear - 1) // 3).astype(int); a = df.groupby([df.index.year, blk]).agg(n=('obs', 'size'), o=('obs', 'sum'), p=('pr', 'sum'), s=('season', 'first')); a = a[a.n == 3]; out['3day'] = (a.o.values, a.p.values, a.s.values)
    y, m, mo, mp = L.monthly_valid_table(df.index.values, o, p); out['monthly'] = (mo, mp, np.array([D.SEAS[x] for x in m])); out['_monthly_ym'] = (y, m)
    ya, ao, ap = L.annual_table(df.index.values, o, p); out['annual'] = (ao, ap, ya)
    sy = np.where(df.index.month == 12, df.index.year + 1, df.index.year); g = df.groupby([sy, df.season]).agg(n=('obs', 'size'), o=('obs', 'sum'), p=('pr', 'sum')); dd = {'DJF': 90, 'MAM': 92, 'JJAS': 122, 'ON': 61}
    g = g[[n_ >= 0.9 * dd[k[1]] for n_, k in zip(g.n.values, g.index)]]; out['season_total'] = (g.o.values, g.p.values, np.array([k[1] for k in g.index]))
    return out


def station_rows(s, df, variant):
    rows = []; sc = scales(df); ym = sc.pop('_monthly_ym')
    for scale, (o, p, ss) in sc.items():
        mn = 5 if scale == 'annual' else 10; rows.append(dict(variant=variant, station_uid=s, name=NAME(s), scale=scale, season='all', **mrow(o, p, mn)))
        if scale == 'daily':
            for sea in ('DJF', 'MAM', 'JJAS', 'ON'):
                mm = df.season.values == sea
                if mm.sum() >= 100: rows.append(dict(variant=variant, station_uid=s, name=NAME(s), scale='daily', season=sea, **mrow(o[mm], p[mm])))
            w = o >= 1
            if w.sum() >= 30: rows.append(dict(variant=variant, station_uid=s, name=NAME(s), scale='daily_wetdays_obs>=1mm(CONDITIONAL_selection_affected)', season='all', **mrow(o[w], p[w])))
        if scale in ('3day', 'monthly'):
            for sea in ('DJF', 'MAM', 'JJAS', 'ON'):
                mm = ss == sea
                if mm.sum() >= 12: rows.append(dict(variant=variant, station_uid=s, name=NAME(s), scale=scale, season=sea, **mrow(o[mm], p[mm])))
        if scale == 'season_total':
            for sea in ('DJF', 'MAM', 'JJAS', 'ON'):
                mm = ss == sea
                if mm.sum() >= 6: rows.append(dict(variant=variant, station_uid=s, name=NAME(s), scale='season_total', season=sea, **mrow(o[mm], p[mm], 6)))
    mo, mp = sc['monthly'][0], sc['monthly'][1]; y, m = ym
    for mode in ('in_sample', 'loyo'):
        rows.append(dict(variant=variant, station_uid=s, name=NAME(s), scale=f'monthly_anomaly_{mode}(A1_post_hoc)', season='all', n=len(mo), r=L.anomaly_r(y, m, mo, mp, mode) if len(mo) >= 24 else np.nan))
    return rows


def cat_rows(s, df, variant):
    rows = []; o, p = df.obs.values, df.pr.values; wet = o[o >= 1]; p95 = float(np.percentile(wet, 95)) if len(wet) >= 50 else np.nan
    for thr, lab in ((1, '1mm'), (10, '10mm'), (20, '20mm'), (p95, 'station_p95_of_obs_wetdays')):
        if not np.isfinite(thr): continue
        for sea in ('all', 'JJAS'):
            mm = np.ones(len(df), bool) if sea == 'all' else df.season.values == 'JJAS'
            if mm.sum() >= 100: a, b, c, d = L.contingency(o[mm], p[mm], thr); rows.append(dict(variant=variant, station_uid=s, name=NAME(s), season=sea, threshold=lab, threshold_mm=round(thr, 2), n=int(mm.sum()), **L.cat_scores(a, b, c, d)))
    return rows


VARIANTS = {'primary_lag0_cell_flagsmasked': dict(mask='ALL'), 'sens_lag-1': dict(mask='ALL', lag=-1), 'sens_3x3mean': dict(mask='ALL', mode='mean3'), 'sens_flags_kept': dict(mask='NONE'),
            'sens_mask_R01R02_only': dict(mask='R01R02'), 'sens_mask_R03_only': dict(mask='R03')}
rows = []; cats = []; DF = {}
for vn, kw in VARIANTS.items():
    for s in D.S17:
        df = D.build(s, **kw)
        if df is None or len(df) < 200: continue
        if vn.startswith('primary'): DF[s] = df
        rows += station_rows(s, df, vn); cats += cat_rows(s, df, vn)
R = pd.DataFrame(rows); C = pd.DataFrame(cats); R.to_csv(os.path.join(OUT, 'station_metrics_long.csv'), index=False, mode='x', encoding='utf-8-sig'); C.to_csv(os.path.join(OUT, 'categorical_long.csv'), index=False, mode='x', encoding='utf-8-sig')

# ---- summaries by station set
def wide(Rv):
    g = lambda scale, col, season='all': Rv[(Rv.scale == scale) & (Rv.season == season)].set_index('station_uid')[col]
    w = pd.DataFrame({'daily_r': g('daily', 'r'), 'daily_kge': g('daily', 'kge'), 'daily_rel_bias_pct': g('daily', 'rel_bias_pct'), '3day_r': g('3day', 'r'), 'monthly_rel_bias_pct': g('monthly', 'rel_bias_pct'),
                      'monthly_r': g('monthly', 'r'), 'monthly_kge': g('monthly', 'kge'), 'monthly_anom_r': g('monthly_anomaly_in_sample(A1_post_hoc)', 'r'), 'monthly_anom_r_loyo': g('monthly_anomaly_loyo(A1_post_hoc)', 'r'),
                      'annual_rel_bias_pct': g('annual', 'rel_bias_pct'), 'annual_r': g('annual', 'r'), 'annual_n_years': g('annual', 'n'), 'wetdayonly_rel_bias_pct': g('daily_wetdays_obs>=1mm(CONDITIONAL_selection_affected)', 'rel_bias_pct')})
    for sea in ('DJF', 'MAM', 'JJAS', 'ON'): w[f'season_total_r_{sea}'] = g('season_total', 'r', sea)
    return w


sumrows = []
for vn in VARIANTS:
    W = wide(R[R.variant == vn])
    for setname, st in (('PRIMARY_16_in_basin', D.S16), ('SENSITIVITY_17_with_Tansen', D.S17)):
        sub = W.loc[[s for s in st if s in W.index]]
        for c in sub.columns:
            v = sub[c].dropna(); sumrows.append(dict(variant=vn, station_set=setname, metric=c, n_stations=len(v), median=v.median() if len(v) else np.nan, q25=v.quantile(.25) if len(v) else np.nan, q75=v.quantile(.75) if len(v) else np.nan, min=v.min() if len(v) else np.nan, max=v.max() if len(v) else np.nan))
pd.DataFrame(sumrows).to_csv(os.path.join(OUT, 'summary_by_station_set.csv'), index=False, mode='x', encoding='utf-8-sig')
CS = []
for vn in VARIANTS:
    for setname, st in (('PRIMARY_16_in_basin', D.S16), ('SENSITIVITY_17_with_Tansen', D.S17)):
        sub = C[(C.variant == vn) & C.station_uid.isin(st)]
        for (sea, thr), g in sub.groupby(['season', 'threshold']):
            CS.append(dict(variant=vn, station_set=setname, season=sea, threshold=thr, n_stations=len(g), **{f'median_{k}': g[k].median() for k in ('POD', 'FAR', 'CSI', 'FBI', 'HSS', 'SEDI')}, n_station_SEDI_defined=int(g.SEDI.notna().sum())))
pd.DataFrame(CS).to_csv(os.path.join(OUT, 'categorical_summary_by_station_set.csv'), index=False, mode='x', encoding='utf-8-sig')
W0 = wide(R[R.variant == 'primary_lag0_cell_flagsmasked']); W0.to_csv(os.path.join(OUT, 'primary_station_wide_metrics.csv'), encoding='utf-8-sig', mode='x')

# ---- anomaly documentation + independent re-implementation
doc = []; clim = []
for s in D.S17:
    df = DF[s]; y, m, mo, mp = L.monthly_valid_table(df.index.values, df.obs.values, df.pr.values)
    t = pd.DataFrame(dict(y=y, m=m, o=mo, p=mp)); t['oa'] = t.o - t.groupby('m').o.transform('mean'); t['pa'] = t.p - t.groupby('m').p.transform('mean'); r_ind = float(np.corrcoef(t.oa, t.pa)[0, 1])
    t['oa_l'] = t.o - t.apply(lambda r_: t[(t.m == r_.m) & (t.y != r_.y)].o.mean(), axis=1); t['pa_l'] = t.p - t.apply(lambda r_: t[(t.m == r_.m) & (t.y != r_.y)].p.mean(), axis=1); r_ind_l = float(np.corrcoef(t.oa_l, t.pa_l)[0, 1])
    allm = pd.period_range(f'{D.Y0}-01', f'{D.Y1}-12', freq='M'); have = set(zip(y, m)); excl = [str(x) for x in allm if (x.year, x.month) not in have]
    doc.append(dict(station_uid=s, name=NAME(s), n_months_in_period=len(allm), n_months_included=len(t), n_months_excluded_missing=len(excl), min_months_per_calendar_month=int(t.groupby('m').size().min()), max_months_per_calendar_month=int(t.groupby('m').size().max()),
                    pooled_monthly_r=L.pearson(mo, mp), anom_r_lib_in_sample=L.anomaly_r(y, m, mo, mp), anom_r_independent_pandas=r_ind, abs_diff=abs(L.anomaly_r(y, m, mo, mp) - r_ind), anom_r_lib_loyo=L.anomaly_r(y, m, mo, mp, 'loyo'), anom_r_indep_loyo=r_ind_l, abs_diff_loyo=abs(L.anomaly_r(y, m, mo, mp, 'loyo') - r_ind_l), excluded_months=';'.join(excl)))
    for mm_, g in t.groupby('m'): clim.append(dict(station_uid=s, name=NAME(s), calendar_month=mm_, n_years_included=len(g), baseline_obs_mm=g.o.mean(), baseline_product_mm=g.p.mean()))
pd.DataFrame(doc).to_csv(os.path.join(OUT, 'anomaly_method_verification.csv'), index=False, mode='x', encoding='utf-8-sig'); pd.DataFrame(clim).to_csv(os.path.join(OUT, 'anomaly_baselines_by_station_month.csv'), index=False, mode='x', encoding='utf-8-sig')

# ---- annual: n complete years per station
ann = []
for s in D.S17:
    df = DF[s]; ya, ao, ap = L.annual_table(df.index.values, df.obs.values, df.pr.values)
    ann.append(dict(station_uid=s, name=NAME(s), in_primary16=s in D.S16, n_complete_years=len(ya), years=';'.join(map(str, ya)), obs_annual_mean_mm=ao.mean() if len(ya) else np.nan, prod_annual_mean_mm=ap.mean() if len(ya) else np.nan, annual_rel_bias_pct=L.rel_bias(ao, ap) if len(ya) else np.nan,
                    annual_r=L.pearson(ao, ap) if len(ya) >= 5 else np.nan, annual_rho=spearmanr(ao, ap)[0] if len(ya) >= 5 else np.nan, interpretation_flag='record too short (<~30 yr): annual r is NOT robust predictive skill' if len(ya) < 30 else ''))
pd.DataFrame(ann).to_csv(os.path.join(OUT, 'annual_by_station_n_years.csv'), index=False, mode='x', encoding='utf-8-sig')

# ---- leave-one-station-out (primary 16)
loso = []; Wp = W0.loc[D.S16]; mets = ['daily_r', 'daily_kge', 'daily_rel_bias_pct', '3day_r', 'monthly_rel_bias_pct', 'monthly_r', 'monthly_kge', 'monthly_anom_r', 'annual_rel_bias_pct', 'annual_r'] + [f'season_total_r_{x}' for x in ('DJF', 'MAM', 'JJAS', 'ON')]
for mt in mets:
    full = Wp[mt].median()
    for s in D.S16:
        rest = Wp.drop(index=s)[mt]; loso.append(dict(metric=mt, omitted=s, omitted_name=NAME(s), full_median=full, median_without=rest.median(), delta=rest.median() - full))
LO = pd.DataFrame(loso); LO.to_csv(os.path.join(OUT, 'loso_all.csv'), index=False, mode='x', encoding='utf-8-sig')
LS = LO.assign(a=LO.delta.abs()).sort_values('a', ascending=False).groupby('metric').head(1).drop(columns='a'); LS = LS.merge(LO.groupby('metric').delta.agg(max_delta='max', min_delta='min').reset_index(), on='metric'); LS.to_csv(os.path.join(OUT, 'loso_most_influential_by_metric.csv'), index=False, mode='x', encoding='utf-8-sig')
bands = Wp.join(D.rep[['band_by_metadata_elev']]); bl = []
for b, g in bands.groupby('band_by_metadata_elev'):
    for mt in ('monthly_rel_bias_pct', 'monthly_kge', 'monthly_anom_r'):
        full = g[mt].median(); row = dict(band=b, n_stations=len(g), metric=mt, median_all=full, stations=';'.join(NAME(x) for x in g.index))
        if len(g) >= 3:
            for s in g.index: row[f'median_without_{NAME(s)}'] = g.drop(index=s)[mt].median()
        else: row['note'] = 'fewer than 3 stations: band median is not stable; leave-one-out undefined'
        bl.append(row)
pd.DataFrame(bl).to_csv(os.path.join(OUT, 'loso_by_elevation_band.csv'), index=False, mode='x', encoding='utf-8-sig')

# ---- cell-edge / neighbour-cell / datum-shift sensitivity
ce = []; shifts = []
def quick(df):
    y, m, mo, mp = L.monthly_valid_table(df.index.values, df.obs.values, df.pr.values); k = L.kge_parts(mo, mp)
    return dict(daily_r=L.pearson(df.obs.values, df.pr.values), monthly_rel_bias_pct=L.rel_bias(mo, mp), monthly_kge=k['kge'], monthly_anom_r=L.anomaly_r(y, m, mo, mp) if len(mo) >= 24 else np.nan)
for s in D.S17:
    e = D.edge_km(s); i0, j0 = D.cell_rc(s)
    for di in (-1, 0, 1):
        for dj in (-1, 0, 1):
            df = D.build(s, mask='ALL', mode='cell', di=di, dj=dj)
            if df is None or len(df) < 200: continue
            ce.append(dict(station_uid=s, name=NAME(s), cell='own' if (di, dj) == (0, 0) else f'dRow{di:+d}_dCol{dj:+d}', **quick(df)))
    for mode in ('mean3', 'bilinear'):
        df = D.build(s, mask='ALL', mode=mode); ce.append(dict(station_uid=s, name=NAME(s), cell=mode, **quick(df)))
    dla = 0.26 / 111.2; dlo = 0.26 / (111.2 * math.cos(math.radians(D.sm.loc[s, 'lat']))); changed = []
    for a in (-1, 0, 1):
        for b in (-1, 0, 1):
            if (a, b) != (0, 0) and D.cell_rc(s, a * dla, b * dlo) != (i0, j0): changed.append(f'{a:+d},{b:+d}')
    shifts.append(dict(station_uid=s, name=NAME(s), lat=D.sm.loc[s, 'lat'], lon=D.sm.loc[s, 'lon'], **e, shift_0p26km_changes_cell_in_n_of_8_directions=len(changed), directions_changing_cell=';'.join(changed)))
CE = pd.DataFrame(ce); CE.to_csv(os.path.join(OUT, 'cell_neighbour_sensitivity_long.csv'), index=False, mode='x', encoding='utf-8-sig'); pd.DataFrame(shifts).to_csv(os.path.join(OUT, 'cell_edge_distance_and_datum_shift.csv'), index=False, mode='x', encoding='utf-8-sig')
cs = []
for s, g in CE.groupby('station_uid'):
    nb = g[g.cell.str.startswith('dRow')]; own = g[g.cell == 'own'].iloc[0]; allc = pd.concat([nb, g[g.cell == 'own']])
    cs.append(dict(station_uid=s, name=NAME(s), own_monthly_rel_bias=own.monthly_rel_bias_pct, own_monthly_kge=own.monthly_kge, own_daily_r=own.daily_r, own_anom_r=own.monthly_anom_r,
                   bias_range_3x3_cells=allc.monthly_rel_bias_pct.max() - allc.monthly_rel_bias_pct.min(), kge_range_3x3_cells=allc.monthly_kge.max() - allc.monthly_kge.min(), anom_r_range_3x3_cells=allc.monthly_anom_r.max() - allc.monthly_anom_r.min(),
                   best_kge_cell=allc.loc[allc.monthly_kge.idxmax(), 'cell'], own_cell_kge_rank_of_9=int((allc.monthly_kge > own.monthly_kge).sum() + 1),
                   bilinear_minus_own_bias=g[g.cell == 'bilinear'].monthly_rel_bias_pct.iloc[0] - own.monthly_rel_bias_pct, mean3_minus_own_bias=g[g.cell == 'mean3'].monthly_rel_bias_pct.iloc[0] - own.monthly_rel_bias_pct))
CSm = pd.DataFrame(cs).merge(pd.DataFrame(shifts)[['station_uid', 'min_km_to_any_edge', 'shift_0p26km_changes_cell_in_n_of_8_directions']], on='station_uid'); CSm.to_csv(os.path.join(OUT, 'cell_neighbour_sensitivity_summary.csv'), index=False, mode='x', encoding='utf-8-sig')

# ---- QC-flag influence; no adjudication of flagged values
fl = D.FLAGS[D.FLAGS.station_uid.isin(D.S17) & (D.FLAGS.date.dt.year >= D.Y0) & (D.FLAGS.date.dt.year <= D.Y1)].copy(); recs = []
for _, r_ in fl.iterrows():
    s, d = r_.station_uid, r_.date; i, j = D.cell_rc(s); ci = D.IDX.get_loc(d); v = float(D.OBS[s].get(d, np.nan)); win = D.CUBE[ci, max(i - 1, 0):i + 2, max(j - 1, 0):j + 2]
    ms = D.OBS[s][(D.OBS[s].index.year == d.year) & (D.OBS[s].index.month == d.month)]; cm = D.CUBE[(D.IDX.year == d.year) & (D.IDX.month == d.month), i, j].sum()
    recs.append(dict(station_uid=s, name=NAME(s), date=d.date(), flag_code=r_.flag_code, dhm_value_mm=v, chirps_cell_same_day=D.CUBE[ci, i, j], chirps_cell_prev_day=D.CUBE[ci - 1, i, j], chirps_cell_next_day=D.CUBE[min(ci + 1, len(D.IDX) - 1), i, j], chirps_3x3_max_same_day=win.max(),
                     dhm_month_total_mm=ms.sum(), dhm_month_n_days=len(ms), flagged_share_of_dhm_month_total=v / ms.sum() if ms.sum() > 0 else np.nan, chirps_cell_month_total_mm=cm, dhm_month_total_without_flagged_mm=ms.sum() - v))
pd.DataFrame(recs).sort_values(['station_uid', 'date']).to_csv(os.path.join(OUT, 'qc_flagged_precip_days_context.csv'), index=False, mode='x', encoding='utf-8-sig')
qi = []
for s in D.S17:
    row = dict(station_uid=s, name=NAME(s), in_primary16=s in D.S16, n_flagged_days_in_period=int(((fl.station_uid == s)).sum()))
    for vn, lab in (('primary_lag0_cell_flagsmasked', 'masked_all'), ('sens_flags_kept', 'unmasked'), ('sens_mask_R01R02_only', 'mask_R01R02_only'), ('sens_mask_R03_only', 'mask_R03_only')):
        Rv = R[(R.variant == vn) & (R.station_uid == s)]; g = lambda sc, c, se='all': Rv[(Rv.scale == sc) & (Rv.season == se)][c].iloc[0]
        row.update({f'{lab}__daily_n': g('daily', 'n'), f'{lab}__daily_obs_mean': g('daily', 'obs_mean'), f'{lab}__daily_r': g('daily', 'r'), f'{lab}__daily_rel_bias_pct': g('daily', 'rel_bias_pct'), f'{lab}__monthly_rel_bias_pct': g('monthly', 'rel_bias_pct'), f'{lab}__monthly_kge': g('monthly', 'kge'),
                    f'{lab}__annual_rel_bias_pct': g('annual', 'rel_bias_pct'), f'{lab}__rmse_daily': g('daily', 'rmse')})
    row['delta_monthly_rel_bias_unmasked_minus_masked'] = row['unmasked__monthly_rel_bias_pct'] - row['masked_all__monthly_rel_bias_pct']; row['delta_monthly_kge_unmasked_minus_masked'] = row['unmasked__monthly_kge'] - row['masked_all__monthly_kge']; qi.append(row)
QI = pd.DataFrame(qi); QI.to_csv(os.path.join(OUT, 'qc_influence_by_station.csv'), index=False, mode='x', encoding='utf-8-sig')

# ---- elevation descriptive associations with confounding
E = W0.join(D.rep[['metadata_elev_m', 'band_by_metadata_elev', 'chirps_cell_mean_dem_elev_m', 'station_minus_cell_mean_elev_m', 'lat', 'lon', 'in_D9_catchments']]); E.insert(0, 'name', [NAME(s) for s in E.index]); E['in_primary16'] = [s in D.S16 for s in E.index]
E.to_csv(os.path.join(OUT, 'elevation_station_table.csv'), encoding='utf-8-sig', mode='x')
cor = []
for setname, st in (('PRIMARY_16', D.S16), ('SENS_17', D.S17)):
    sub = E.loc[st]
    for a in ('metadata_elev_m', 'lat', 'lon', 'chirps_cell_mean_dem_elev_m'):
        for b in ('monthly_rel_bias_pct', 'monthly_kge', 'monthly_anom_r', 'daily_r', 'annual_rel_bias_pct', 'lat', 'lon', 'metadata_elev_m', 'station_minus_cell_mean_elev_m'):
            if a == b: continue
            v = sub[[a, b]].dropna(); cor.append(dict(station_set=setname, x=a, y=b, n=len(v), spearman_rho=spearmanr(v[a], v[b])[0] if len(v) >= 5 else np.nan))
pd.DataFrame(cor).to_csv(os.path.join(OUT, 'elevation_confounding_rank_correlations.csv'), index=False, mode='x', encoding='utf-8-sig')
bt = []
for b, g in E.loc[D.S16].groupby('band_by_metadata_elev'):
    bt.append(dict(band=b, n_stations=len(g), stations=';'.join(g.name), median_lat=g.lat.median(), median_lon=g.lon.median(), median_monthly_rel_bias_pct=g.monthly_rel_bias_pct.median(), min_bias=g.monthly_rel_bias_pct.min(), max_bias=g.monthly_rel_bias_pct.max(), median_monthly_kge=g.monthly_kge.median(), min_kge=g.monthly_kge.min(), median_anom_r=g.monthly_anom_r.median(), median_daily_r=g.daily_r.median(), note='descriptive only; band is confounded with geographic position (lat/lon/rain shadow) and station-cell elevation mismatch'))
pd.DataFrame(bt).to_csv(os.path.join(OUT, 'elevation_band_descriptive.csv'), index=False, mode='x', encoding='utf-8-sig')

# ---- gauge support catchment x band
cb = pd.read_csv(os.path.join(D.PD, 'catchment_climate_chirps_v3', 'catchment_elevation_band_areas_90m.csv')); BN = ['B1 <500', 'B2 500-<1000', 'B3 1000-<1500', 'B4 1500-<2000', 'B5 2000-<3000', 'B6 3000-<4000', 'B7 >=4000']
mem = {s: str(D.rep.loc[s, 'in_D9_catchments']).split(';') for s in D.S16}; stb = {s: D.rep.loc[s, 'band_by_metadata_elev'] for s in D.S16}; gs = []
for _, r_ in cb.iterrows():
    cid = f"{r_['station']:g}"; tot = r_['dem_area_km2']
    for k, b in enumerate(BN):
        a = r_[f'area_km2_{b}']; names = [NAME(s) for s in D.S16 if cid in [f'{float(x):g}' if x.replace('.', '').isdigit() else x for x in mem[s]] and stb[s] == f'B{k + 1}']; n = len(names)
        gs.append(dict(catchment=cid, band=b, area_km2=a, pct_of_catchment=100 * a / tot, n_primary_rain_stations_inside_catchment_and_band=n, stations=';'.join(names), support='NO gauge in this catchment-band: catchment-scale value is extrapolation only' if n == 0 else ('single gauge: station-level validation only; not spatially representative' if n == 1 else 'two or more gauges: minimal spatial replication (still limited by cell-elevation mismatch)')))
G = pd.DataFrame(gs); G.to_csv(os.path.join(OUT, 'gauge_support_catchment_by_band.csv'), index=False, mode='x', encoding='utf-8-sig')
G.groupby('catchment').apply(lambda g: pd.Series(dict(pct_area_in_bands_with_no_gauge=g[g.n_primary_rain_stations_inside_catchment_and_band == 0].pct_of_catchment.sum(), pct_area_in_bands_with_one_gauge=g[g.n_primary_rain_stations_inside_catchment_and_band == 1].pct_of_catchment.sum(),
                                                                         pct_area_in_bands_with_ge2_gauges=g[g.n_primary_rain_stations_inside_catchment_and_band >= 2].pct_of_catchment.sum(), n_primary_stations_in_catchment=len({n for x in g.stations for n in x.split(';') if n})))).reset_index().to_csv(os.path.join(OUT, 'gauge_support_catchment_summary.csv'), index=False, mode='x', encoding='utf-8-sig')
pb = pd.read_csv(os.path.join(D.PD, 'elevation_band_areas_full_dem', 'band_areas_full_dem.csv')).iloc[:7]; pol = []
for k, r_ in pb.iterrows():
    names = [NAME(s) for s in D.S16 if stb[s] == f'B{k + 1}']; pol.append(dict(band=r_['band'], polygon_area_km2=r_['area_km2_scaled_to_equal_area_polygon'], pct_of_polygon=r_['percent_of_polygon'], n_primary_rain_stations=len(names), stations=';'.join(names)))
pd.DataFrame(pol).to_csv(os.path.join(OUT, 'gauge_support_polygon_by_band.csv'), index=False, mode='x', encoding='utf-8-sig')
json.dump(dict(script='r10_precip_eval_v2.py', run_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(), primary_stations=D.S16, sensitivity_adds=[s for s in D.S17 if s not in D.S16], period=[D.Y0, D.Y1], variants=VARIANTS, status='core evaluation with post-hoc deseasonalised metrics', note='bootstrap in r10b'), open(os.path.join(OUT, 'run_record.json'), 'x'), indent=1, default=str)
print('done', len(R), len(C))
