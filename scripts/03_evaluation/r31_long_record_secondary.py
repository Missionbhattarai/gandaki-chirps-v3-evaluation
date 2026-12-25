# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""Long-record secondary evaluation (exploratory, 1981-2022). Run with env GX_SET=long, GX_PERIOD=1981-2022 through r29:
  (a) representativeness of 2011-2022 vs 1981-2010 (annual, JJAS gauge totals);
  (b) CHIRPS skill by period (P1 1981-1995, P2 1996-2010, P3 2011-2022) vs CHC used-station-list match status (r17 tier rules, applied to the
      CHC used-list table already extracted in chc_station_lists; sampled months 1981.07, 1990.07, 2000.07, 2005.07, all 2011-2024 months);
  (c) homogeneity screening is done separately (r19 method).
Usage: set GX_SET=long; set GX_PERIOD=1981-2022; python -I r29_run_expanded.py r31_long_record_secondary.py <new_output_folder>"""
import sys, os, re, math, difflib, json
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import precip_data as D, eval_lib as L
assert D.Y0 == 1981 and D.Y1 == 2022
OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False)
CHC = os.path.join(D.PD, 'chc_station_lists', 'chc_stationsUsed_unique_stations_nepal_region.csv')
STOP = {'AIRPORT', 'AGRIC', 'AGRICULTURE', 'STN', 'MET', 'STATION', 'NFI', 'FIELD', 'OFFICE', 'RIVER', 'AT', 'GAUN', 'BAZAR', 'BAZAAR', 'N', 'F', 'I'}
norm = lambda s: ' '.join(t for t in re.sub(r'[^A-Z0-9 ]', ' ', str(s).upper().replace('_', ' ')).split() if t not in STOP)
sim = lambda a, b: difflib.SequenceMatcher(None, norm(a), norm(b)).ratio()


def hav(la1, lo1, la2, lo2):
    p = math.pi / 180; a = math.sin((la2 - la1) * p / 2) ** 2 + math.cos(la1 * p) * math.cos(la2 * p) * math.sin((lo2 - lo1) * p / 2) ** 2; return 2 * 6371.0 * math.asin(math.sqrt(a))


U = pd.read_csv(CHC)
STNS = [s for s in D.S16 if s in D.OBS]
PER = {'P1_1981_1995': (1981, 1995), 'P2_1996_2010': (1996, 2010), 'P3_2011_2022': (2011, 2022)}
mrows = []
for s in STNS:
    la, lo, nm = D.sm.loc[s, 'lat'], D.sm.loc[s, 'lon'], D.sm.loc[s, 'name']; best = None
    for _, c in U.iterrows():
        km = hav(la, lo, c.latitude, c.longitude); ns = sim(nm, c['name']); eq = norm(nm) == norm(c['name']) and norm(c['name']) != ''
        tier = 'PROBABLE' if (km <= 3 and ns >= 0.8) or (eq and km <= 5) else ('POSSIBLE' if km <= 10 or (ns >= 0.8 and km <= 25) else None)
        if tier and (best is None or (tier == 'PROBABLE', -km) > (best[0] == 'PROBABLE', -best[1])): best = (tier, km, ns, c['name'], str(c.months_present))
    mp = best[4].split(';') if best else []
    pre = [m for m in mp if float(m) < 2011]; post = [m for m in mp if float(m) >= 2011]
    n25 = {k: int(sum(1 for _, c in U.iterrows() if hav(la, lo, c.latitude, c.longitude) <= 25 and any(a <= float(m) < b + 1 for m in str(c.months_present).split(';')))) for k, (a, b) in PER.items()}
    mrows.append(dict(station_uid=s, name=nm, tier=best[0] if best else 'UNMATCHED', km=best[1] if best else np.nan, name_sim=best[2] if best else np.nan, chc_name=best[3] if best else '',
                      in_used_list_pre2011_sampled=len(pre), in_used_list_2011_2024_months=len(post), **{f'n_used_within25km_{k}': v for k, v in n25.items()}))
M = pd.DataFrame(mrows); M.to_csv(os.path.join(OUT, 'chc_used_list_match_expanded.csv'), index=False, mode='x', encoding='utf-8-sig')
# (b) period skill
prow = []
for s in STNS:
    df = D.build(s, mask='ALL')
    for k, (a, b) in PER.items():
        d = df[(df.index.year >= a) & (df.index.year <= b)]
        yrs = d.groupby(d.index.year).size(); ny = int((yrs >= 0.9 * 365).sum())
        if ny < 8: continue
        y, m, o, p = L.monthly_valid_table(d.index.values.astype('datetime64[D]'), d.obs.values, d.pr.values)
        prow.append(dict(station_uid=s, period=k, n_complete_years=ny, daily_r=L.pearson(d.obs, d.pr), rel_bias_pct=L.rel_bias(d.obs, d.pr), monthly_anom_r=L.anomaly_r(y, m, o, p), kge=L.kge_parts(d.obs, d.pr)[0] if isinstance(L.kge_parts(d.obs, d.pr), tuple) else L.kge_parts(d.obs, d.pr)))
PS = pd.DataFrame(prow).merge(M[['station_uid', 'name', 'tier', 'in_used_list_pre2011_sampled', 'in_used_list_2011_2024_months']], on='station_uid'); PS.to_csv(os.path.join(OUT, 'skill_by_period_station.csv'), index=False, mode='x', encoding='utf-8-sig')
PS['grp'] = np.where((PS.tier == 'PROBABLE') & (PS.in_used_list_pre2011_sampled > 0), 'probable_in_pre2011_lists', 'not_matched')
W = PS.pivot_table(index=['station_uid', 'grp'], columns='period', values=['daily_r', 'monthly_anom_r', 'rel_bias_pct']).dropna()
sm_rows = []
for g, gg in W.groupby(level='grp'):
    for met in ('daily_r', 'monthly_anom_r', 'rel_bias_pct'):
        for pp in ('P1_1981_1995', 'P2_1996_2010'):
            dlt = gg[(met, pp)] - gg[(met, 'P3_2011_2022')]
            sm_rows.append(dict(group=g, metric=met, earlier_period=pp, n_stations=len(gg), median_earlier=gg[(met, pp)].median(), median_P3=gg[(met, 'P3_2011_2022')].median(), median_paired_diff_earlier_minus_P3=dlt.median(), n_earlier_better=int((dlt > 0).sum()) if met != 'rel_bias_pct' else int((gg[(met, pp)].abs() < gg[(met, 'P3_2011_2022')].abs()).sum())))
S = pd.DataFrame(sm_rows); S.to_csv(os.path.join(OUT, 'skill_by_period_group_summary.csv'), index=False, mode='x', encoding='utf-8-sig')
# (a) representativeness
rr = []
for s in STNS:
    o = D.OBS[s]; o = o[o.index.year <= 2022]; F = o.groupby(o.index.year).agg(['count', 'sum']); J = o[o.index.month.isin([6, 7, 8, 9])].groupby(o[o.index.month.isin([6, 7, 8, 9])].index.year).agg(['count', 'sum'])
    ok = F[F['count'] >= 0.9 * 365]; okj = J[J['count'] >= 0.9 * 122]
    a1, a2 = ok[(ok.index >= 1981) & (ok.index <= 2010)], ok[ok.index >= 2011]; j1, j2 = okj[(okj.index >= 1981) & (okj.index <= 2010)], okj[okj.index >= 2011]
    if len(a1) >= 20 and len(a2) >= 8:
        rr.append(dict(station_uid=s, name=D.sm.loc[s, 'name'], elev_m=D.sm.loc[s, 'elevation_m'], n_1981_2010=len(a1), n_2011_2022=len(a2), annual_1981_2010=a1['sum'].mean(), annual_2011_2022=a2['sum'].mean(), annual_change_pct=100 * (a2['sum'].mean() / a1['sum'].mean() - 1),
                       jjas_change_pct=100 * (j2['sum'].mean() / j1['sum'].mean() - 1) if len(j1) >= 20 and len(j2) >= 8 else np.nan, pct_rank_2011_2022_mean_in_1981_2010=100 * (a1['sum'] < a2['sum'].mean()).mean()))
R = pd.DataFrame(rr); R.to_csv(os.path.join(OUT, 'representativeness_2011_2022_vs_1981_2010.csv'), index=False, mode='x', encoding='utf-8-sig')
json.dump(dict(script='r31_long_record_secondary.py', stations=len(STNS), periods=PER), open(os.path.join(OUT, 'run_record.json'), 'x'), indent=1)
pd.set_option('display.width', 250); print(M.tier.value_counts().to_dict(), 'probable with pre-2011 presence:', int(((M.tier == 'PROBABLE') & (M.in_used_list_pre2011_sampled > 0)).sum()), 'probable in 2011-2024 months:', int(((M.tier == 'PROBABLE') & (M.in_used_list_2011_2024_months > 0)).sum()))
print(M[M.tier == 'PROBABLE'][['name', 'chc_name', 'km', 'name_sim', 'in_used_list_pre2011_sampled', 'in_used_list_2011_2024_months']].round(2).to_string())
print(S.round(3).to_string())
print(PS.groupby('period')[['daily_r', 'monthly_anom_r', 'rel_bias_pct']].median().round(3), PS.groupby('period').size())
print(R[['annual_change_pct', 'jjas_change_pct', 'pct_rank_2011_2022_mean_in_1981_2010']].describe().round(1).to_string())
