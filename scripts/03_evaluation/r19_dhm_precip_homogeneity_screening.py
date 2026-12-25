# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""R19: flag-only screening of DHM daily rainfall series for discontinuities and reporting-practice changes NOT an evaluation of CHIRPS; no CHIRPS data used.
Per station-year: completeness, total, wet-day frequency (>=1 mm), wet-day intensity, reporting resolution (share of integer wet-day values), longest Jun-Sep zero run, QC-flag count.
Relative screening: log ratio of the station's annual total to the median of the other stations' totals in the same complete year (needs >=4 reference stations; neighbours are not independent of one another and
are not homologous in elevation, so this is a screening aid only). Pettitt p (approximate) flags only; records are 2011-2024 (<=14 years), so no break is 'confirmed'. Usage: python -I r19_dhm_precip_homogeneity_screening.py <new_output_folder>"""
import sys, os, json, datetime
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import precip_data as D, trend_lib as T
OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False)
ST = D.S17; rows = []
flagged = D.FLAGSET['ALL']
for s in ST:
    g = D.OBS[s]; g = g[~g.index.duplicated()]
    for y, gg in g.groupby(g.index.year):
        need = 0.9 * (366 if y % 4 == 0 else 365); wet = gg[gg >= 1]; jjas = gg[(gg.index.month >= 6) & (gg.index.month <= 9)]
        full = pd.Series(gg).reindex(pd.date_range(f'{y}-06-01', f'{y}-09-30')); z = (full == 0).astype(int); best = cur = 0
        for v in z.values:
            cur = cur + 1 if v == 1 else 0; best = max(best, cur)
        rows.append(dict(station_uid=s, name=D.sm.loc[s, 'name'], year=y, n_valid=len(gg), complete_year=len(gg) >= need, total_mm=gg.sum(), wet_day_freq_pct=100 * len(wet) / len(gg) if len(gg) else np.nan, mean_wet_day_mm=wet.mean() if len(wet) else np.nan,
                         pct_wet_integer=100 * (wet == wet.round()).mean() if len(wet) else np.nan, max_daily_mm=gg.max(), n_qc_flagged=int(sum(1 for d in gg.index if (s, d) in flagged)), longest_JJAS_zero_run_days=best, n_valid_JJAS=len(jjas)))
Y = pd.DataFrame(rows); Y.to_csv(os.path.join(OUT, 'station_year_screening_table.csv'), index=False, mode='x', encoding='utf-8-sig')
C = Y[Y.complete_year].pivot(index='year', columns='station_uid', values='total_mm'); res = []
for s in ST:
    ref = C.drop(columns=s); ok = C[s].notna() & (ref.notna().sum(axis=1) >= 4); lr = np.log(C[s][ok] / ref[ok].median(axis=1))
    sy = Y[(Y.station_uid == s) & Y.complete_year].set_index('year'); row = dict(station_uid=s, name=D.sm.loc[s, 'name'], n_complete_years=int(C[s].notna().sum()), n_years_with_reference=int(ok.sum()))
    if ok.sum() >= 8:
        x = lr.index.values.astype(float); y = lr.values; pe = T.pettitt(y); sl = T.sen_slope(x, y)[0]; row.update(rel_logratio_pettitt_p=pe['p_approx'], rel_logratio_break_after_year=int(x[pe['change_index_last_of_first_segment']]), rel_logratio_sen_slope_per_decade=10 * sl)
    for col in ('pct_wet_integer', 'wet_day_freq_pct'):
        v = sy[col].dropna()
        if len(v) >= 8: pe = T.pettitt(v.values); row[f'{col}_pettitt_p'] = pe['p_approx']; row[f'{col}_break_after_year'] = int(v.index.values[pe['change_index_last_of_first_segment']])
        row[f'{col}_min'] = sy[col].min(); row[f'{col}_max'] = sy[col].max()
    row['n_years_longest_JJAS_zero_run_ge20'] = int((Y[(Y.station_uid == s)].longest_JJAS_zero_run_days >= 20).sum()); row['n_years_zero_run_ge20_with_valid_JJAS_ge110'] = int(((Y.station_uid == s) & (Y.longest_JJAS_zero_run_days >= 20) & (Y.n_valid_JJAS >= 110)).sum())
    fl = []
    for k in ('rel_logratio', 'pct_wet_integer', 'wet_day_freq_pct'):
        p = row.get(f'{k}_pettitt_p')
        if p is not None and p < 0.10: fl.append(f'{k}: possible discontinuity after {row[k + "_break_after_year"] if k != "rel_logratio" else row["rel_logratio_break_after_year"]} (Pettitt p~{p:.2f})')
    if row['n_years_zero_run_ge20_with_valid_JJAS_ge110']: fl.append('long Jun-Sep zero run(s) >=20 d in near-complete season: check for missing coded as zero')
    row['screening_flags'] = ' | '.join(fl); res.append(row)
R = pd.DataFrame(res); R.to_csv(os.path.join(OUT, 'station_screening_flags.csv'), index=False, mode='x', encoding='utf-8-sig')
json.dump(dict(script='r19_dhm_precip_homogeneity_screening.py', run_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(), note='flag-only; <=14 yr records; no values altered; no CHIRPS used; Pettitt p approximate'), open(os.path.join(OUT, 'run_record.json'), 'x'), indent=1)
print(R[['name', 'n_complete_years', 'rel_logratio_pettitt_p', 'rel_logratio_break_after_year', 'pct_wet_integer_min', 'pct_wet_integer_max', 'n_years_zero_run_ge20_with_valid_JJAS_ge110', 'screening_flags']].round(2).to_string())
