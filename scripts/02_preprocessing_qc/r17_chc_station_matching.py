# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""Match CHC CHIRPS v3 station lists (global.stationsUsed = stations that made it into the FINAL product that month; monthly_station_data = publicly available station data in CHC's CSCD database that month, not all used)
against the DHM station inventory (33 stations in the project station_master) and the 16 in-basin rain stations. Evidence tiers (rules fixed before inspecting matches):
 CONFIRMED : normalised name equal AND distance <= 1 km AND |elevation diff| <= 50 m (elevation only available in CSCD monthly_station_data)  [no shared identifier exists on either side, so identity is never 'proved'].
 PROBABLE  : distance <= 3 km AND (name similarity >= 0.8 OR |dz| <= 100 m)  or name equal AND distance <= 5 km.
 POSSIBLE  : distance <= 10 km, or name similarity >= 0.8 within 25 km.
 UNMATCHED : otherwise.  Names are never matched alone. Proximity of any used station (<=25/50 km) is also reported as potential INDIRECT influence through the pentad blending.
Usage: python -I r17_chc_station_matching.py <new_output_folder>"""
import os
GANDAKI_ROOT = os.environ.get('GANDAKI_ROOT', os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data')))
import sys, os, re, math, difflib, glob
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import chc_lists as C
OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False)
P = GANDAKI_ROOT; CH = os.path.join(P, '01_Raw_Data', '06_Public_Acquired', 'CHC_CHIRPSv3_station_lists'); PD = os.path.join(P, '04_Processed_Data')
sm = pd.read_csv(os.path.join(PD, 'phase2a', 'station_master.csv')); rep = pd.read_csv(os.path.join(PD, 'station_representativeness', 'station_representativeness_table.csv')).set_index('station_uid')
S16 = [s for s in rep.index if rep.loc[s, 'precip_24h_valid_days_total'] > 0 and rep.loc[s, 'basin_class'] == 'IN_BASIN']
STOP = {'AIRPORT', 'AGRIC', 'AGRICULTURE', 'STN', 'MET', 'STATION', 'NFI', 'FIELD', 'OFFICE', 'RIVER', 'AT', 'GAUN', 'BAZAR', 'BAZAAR', 'N', 'F', 'I'}


def norm(s): return ' '.join(t for t in re.sub(r'[^A-Z0-9 ]', ' ', str(s).upper().replace('|', ' ')).split() if t not in STOP)


def hav(la1, lo1, la2, lo2):
    p = math.pi / 180; a = math.sin((la2 - la1) * p / 2) ** 2 + math.cos(la1 * p) * math.cos(la2 * p) * math.sin((lo2 - lo1) * p / 2) ** 2; return 2 * 6371.0 * math.asin(math.sqrt(a))


def sim(a, b):
    a, b = norm(a), norm(b); return difflib.SequenceMatcher(None, a, b).ratio() if a and b else 0.0


def classify(km, nm_eq, ns, dz):
    if nm_eq and km <= 1 and dz is not None and abs(dz) <= 50: return 'CONFIRMED'
    if (km <= 3 and (ns >= 0.8 or (dz is not None and abs(dz) <= 100))) or (nm_eq and km <= 5): return 'PROBABLE'
    if km <= 10 or (ns >= 0.8 and km <= 25): return 'POSSIBLE'
    return 'UNMATCHED'


# ---- load lists
used = []; cscd = []
for f in sorted(glob.glob(os.path.join(CH, 'global.stationsUsed.v3.*.csv'))):
    d = C.read_list(f); d['month'] = os.path.basename(f).split('v3.')[1][:7]; used.append(d)
for f in sorted(glob.glob(os.path.join(CH, 'monthly_station_data_*.csv'))):
    d = C.read_monthly(f); d['month'] = os.path.basename(f).split('data_')[1][:7]; cscd.append(d)
U = pd.concat(used, ignore_index=True); X = pd.concat(cscd, ignore_index=True); X['elev'] = pd.to_numeric(X.elevation, errors='coerce')
BB = lambda d: d[(d.latitude.between(26.0, 30.8)) & (d.longitude.between(79.8, 88.4))]
UN = BB(U); XN = BB(X)
UN.to_csv(os.path.join(OUT, 'chc_stationsUsed_nepal_region_all_sampled_months.csv'), index=False, mode='x', encoding='utf-8-sig'); XN.to_csv(os.path.join(OUT, 'chc_cscd_monthly_station_data_nepal_region_sampled_months.csv'), index=False, mode='x', encoding='utf-8-sig')
# ---- unique CHC stations (Nepal region) with presence by month
u2 = UN.assign(key=lambda d: d.latitude.round(3).astype(str) + '|' + d.longitude.round(3).astype(str) + '|' + d.station_name.str.strip().str.upper()); pres = u2.groupby('key').agg(latitude=('latitude', 'first'), longitude=('longitude', 'first'), country=('country_name', 'first'), name=('station_name', 'first'), months_present=('month', lambda x: ';'.join(sorted(x)))).reset_index(drop=True)
pres['n_sampled_months_present'] = pres.months_present.str.count(';') + 1; pres.to_csv(os.path.join(OUT, 'chc_stationsUsed_unique_stations_nepal_region.csv'), index=False, mode='x', encoding='utf-8-sig')
x2 = XN.assign(key=lambda d: d.id.astype(str) + '|' + d.source); presx = x2.groupby('key').agg(id=('id', 'first'), source=('source', 'first'), latitude=('latitude', 'first'), longitude=('longitude', 'first'), elev=('elev', 'first'), name=('name', 'first'), months_present=('month', lambda x: ';'.join(sorted(x)))).reset_index(drop=True); presx.to_csv(os.path.join(OUT, 'chc_cscd_unique_stations_nepal_region.csv'), index=False, mode='x', encoding='utf-8-sig')
# ---- DHM vs CHC: best candidate per DHM station
rows = []
for _, r in sm.iterrows():
    for lab, T, hasz in (('stationsUsed_final', pres.rename(columns={'name': 'nm'}), False), ('CSCD_available', presx.rename(columns={'name': 'nm'}), True)):
        best = None
        for _, c in T.iterrows():
            km = hav(r.lat, r.lon, c.latitude, c.longitude); nm_eq = norm(r['name']) == norm(c.nm) and norm(c.nm) != ''; ns = sim(r['name'], c.nm); dz = (c.elev - r.elevation_m) if hasz and pd.notna(c.elev) and pd.notna(r.elevation_m) else None
            cls = classify(km, nm_eq, ns, dz); rank = {'CONFIRMED': 0, 'PROBABLE': 1, 'POSSIBLE': 2, 'UNMATCHED': 3}[cls]
            if best is None or (rank, km) < (best[0], best[1]): best = (rank, km, cls, c.nm, c.latitude, c.longitude, dz, ns, nm_eq, c.get('source', ''), c.get('id', ''))
        rows.append(dict(station_uid=r.station_uid, dhm_name=r['name'], dhm_lat=r.lat, dhm_lon=r.lon, dhm_elev_m=r.elevation_m, in_primary16=r.station_uid in S16, chc_list=lab, nearest_best_candidate=best[3], candidate_source=best[9], candidate_id=best[10], distance_km=round(best[1], 2), elev_diff_m=best[6], name_similarity=round(best[7], 2), classification=best[2]))
M = pd.DataFrame(rows); M.to_csv(os.path.join(OUT, 'dhm_to_chc_match_classification.csv'), index=False, mode='x', encoding='utf-8-sig')
# ---- reverse: each CHC Nepal-labelled station vs DHM inventory
rv = []
for lab, T, nmc in (('stationsUsed_final', pres[pres.country.str.contains('Nepal', case=False)], 'name'), ('CSCD_available', presx, 'name')):
    for _, c in T.iterrows():
        d = sorted(((hav(c.latitude, c.longitude, r.lat, r.lon), r['name'], r.station_uid, r.elevation_m) for _, r in sm.iterrows())); km, nm, uid, z = d[0]
        rv.append(dict(chc_list=lab, chc_name=c['name'], chc_lat=c.latitude, chc_lon=c.longitude, chc_source=c.get('source', ''), nearest_dhm_station=nm, nearest_dhm_uid=uid, distance_km=round(km, 2), name_similarity=round(sim(c['name'], nm), 2), classification=classify(km, norm(c['name']) == norm(nm), sim(c['name'], nm), None), months_present=c.months_present))
pd.DataFrame(rv).to_csv(os.path.join(OUT, 'chc_nepal_stations_to_nearest_dhm.csv'), index=False, mode='x', encoding='utf-8-sig')
# ---- proximity of ANY used station (any country) to the 16 in-basin DHM stations, by sampled month
prox = []
for s in S16:
    la, lo = rep.loc[s, 'lat'], rep.loc[s, 'lon']
    for mo, g in U.groupby('month'):
        d = np.array([hav(la, lo, a, b) for a, b in zip(g.latitude.values, g.longitude.values)]); k = np.argsort(d)[:3]
        prox.append(dict(station_uid=s, name=rep.loc[s, 'name'], month=mo, n_used_within_25km=int((d <= 25).sum()), n_used_within_50km=int((d <= 50).sum()), n_used_within_100km=int((d <= 100).sum()), nearest_km=round(float(d[k[0]]), 1), nearest_name=g.station_name.values[k[0]], nearest_country=g.country_name.values[k[0]]))
PX = pd.DataFrame(prox); PX.to_csv(os.path.join(OUT, 'proximity_of_used_stations_to_16_dhm.csv'), index=False, mode='x', encoding='utf-8-sig')
print(M.groupby(['chc_list', 'classification']).size()); print(M[M.in_primary16].groupby(['chc_list', 'classification']).size()); print(pres[pres.country.str.contains('Nepal', case=False)].to_string())
print(PX.groupby('name').agg(n25=('n_used_within_25km', 'max'), n50=('n_used_within_50km', 'max'), n100=('n_used_within_100km', 'max'), nearest=('nearest_km', 'min')).to_string())
