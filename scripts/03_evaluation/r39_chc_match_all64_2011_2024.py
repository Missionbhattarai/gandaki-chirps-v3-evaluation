# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""R39: gauge-independence check for ALL 64 primary gauges (r31 covered only the 49 long-record gauges): CHC stationsUsed entries present in any
sampled 2011-2024 month within 25 km of each gauge, with distance and name. Reads existing r17 matching outputs and the expanded selection table (read-only).
Usage: python -I r39_chc_match_all64_2011_2024.py <new_output_folder>"""
import os
GANDAKI_ROOT = os.environ.get('GANDAKI_ROOT', os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data')))
import sys, os, difflib
sys.dont_write_bytecode = True
import numpy as np, pandas as pd
P = GANDAKI_ROOT; OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False)
U = pd.read_csv(os.path.join(P, '04_Processed_Data', 'chc_station_lists', 'chc_stationsUsed_unique_stations_nepal_region.csv'))
U['m_recent'] = U.months_present.astype(str).apply(lambda s: [m for m in s.split(';') if m[:4].isdigit() and int(m[:4]) >= 2011])
U['m_pre'] = U.months_present.astype(str).apply(lambda s: [m for m in s.split(';') if m[:4].isdigit() and int(m[:4]) < 2011])
sel = pd.read_csv(os.path.join(P, '04_Processed_Data', 'station_selection', 'station_selection_all271.csv'), dtype={'index_number': str})
sel = sel[sel.selected_primary].copy(); assert len(sel) == 64
a2 = sel.index_number.isin(['806', '833']); sel['plat'] = np.where(a2, sel.lat, sel.list_lat); sel['plon'] = np.where(a2, sel.lon, sel.list_lon)
nm = [c for c in sel.columns if c in ('workbook_name', 'name', 'list_name')][0]
def km(la1, lo1, la2, lo2):
    la1, lo1, la2, lo2 = map(np.radians, (la1, lo1, la2, lo2)); a = np.sin((la2 - la1) / 2) ** 2 + np.cos(la1) * np.cos(la2) * np.sin((lo2 - lo1) / 2) ** 2; return 6371 * 2 * np.arcsin(np.sqrt(a))
rows, pairs = [], []
for _, s in sel.iterrows():
    d = km(s.plat, s.plon, U.latitude.values, U.longitude.values)
    sim = U.name.astype(str).apply(lambda n: difflib.SequenceMatcher(None, n.upper(), str(s[nm]).upper()).ratio()).values
    near = np.where(d <= 25)[0]
    for i in near:
        pairs.append(dict(index_number=s.index_number, gauge=s[nm], chc_name=U.name.iloc[i], km=round(float(d[i]), 1), name_sim=round(float(sim[i]), 2), n_months_2011_2024=len(U.m_recent.iloc[i]), n_months_pre2011=len(U.m_pre.iloc[i]), coord_decimals=max(len(str(U.latitude.iloc[i]).split('.')[-1]), len(str(U.longitude.iloc[i]).split('.')[-1]))))
    rec = [i for i in near if len(U.m_recent.iloc[i]) > 0]
    rows.append(dict(index_number=s.index_number, gauge=s[nm], n_chc_used_within25km_2011_2024=len(rec), nearest_recent_km=round(float(d[rec].min()), 1) if rec else np.nan,
                     nearest_recent_name=U.name.iloc[rec[int(np.argmin(d[rec]))]] if rec else '', best_name_sim_recent=round(float(max(sim[rec])), 2) if rec else np.nan,
                     name_match_recent=bool(rec) and max(sim[rec]) >= 0.8 and min(d[rec]) <= 10))
R = pd.DataFrame(rows); R.to_csv(os.path.join(OUT, 'all64_recent_list_proximity.csv'), index=False, mode='x', encoding='utf-8-sig')
pd.DataFrame(pairs).to_csv(os.path.join(OUT, 'all64_chc_pairs_within25km.csv'), index=False, mode='x', encoding='utf-8-sig')
print('gauges with any 2011-2024 used station within 25 km:', int((R.n_chc_used_within25km_2011_2024 > 0).sum()), 'of 64; name+distance matches:', int(R.name_match_recent.sum()))
print(R[R.n_chc_used_within25km_2011_2024 > 0].to_string())
rec_all = U[U.m_recent.str.len() > 0]; print('\nall CHC used entries with 2011-2024 months in Nepal region:'); print(rec_all[['latitude', 'longitude', 'name', 'n_sampled_months_present']].assign(n_recent=rec_all.m_recent.str.len()).to_string())
