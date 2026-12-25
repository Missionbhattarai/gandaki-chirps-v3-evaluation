# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""Expanded-network station selection. Parses the official DHM meteorological station list (PDF, read-only), joins it to the
DHM 1980-2022 file inventory (r27), classifies basin membership with the shared polygon rule, checks listed elevation vs the 270 m DEM, applies the
completeness rule (>= 8 of 12 complete years 2011-2022). No rainfall-vs-CHIRPS comparison here.
Usage: python -I r28_station_selection_expanded.py <r27_folder> <new_output_folder>"""
import os
GANDAKI_ROOT = os.environ.get('GANDAKI_ROOT', os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data')))
import sys, os, re, math, json
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, pymupdf
from matplotlib.path import Path
from p2a_common import read_basin_polygon, dist_to_boundary_km, haversine_m
P = GANDAKI_ROOT
PDF = os.path.join(P, '01_Raw_Data', '06_Public_Acquired', 'DHM_met_station_list', 'Meteorological_station_list.pdf')
IN = os.path.abspath(sys.argv[1]); OUT = os.path.abspath(sys.argv[2]); os.makedirs(OUT, exist_ok=False)
tok = [t.strip() for pg in pymupdf.open(PDF) for t in pg.get_text('text').splitlines() if t.strip()]
isint = lambda s: re.fullmatch(r'\d+', s) is not None; isflt = lambda s: re.fullmatch(r'\d+\.\d+', s) is not None
rows = []; k = 0; sn_expect = 1
while k < len(tok) - 1:
    if tok[k] == str(sn_expect) and isint(tok[k + 1]):
        j = k + 2; txt = []
        while j < len(tok) and not (isflt(tok[j]) and 79 < float(tok[j]) < 89): txt.append(tok[j]); j += 1
        lon, lat = float(tok[j]), float(tok[j + 1])
        if tok[j + 2] == str(sn_expect + 1) and isint(tok[j + 3]) and j + 4 < len(tok) and not isint(tok[j + 4]): el = ''; j += 2   # elevation cell empty
        else: el = tok[j + 2]; j += 3
        pi = [i for i, t in enumerate(txt) if re.fullmatch(r'[1-7]', t)]
        p = pi[-1] if pi else None
        rest = []
        while j < len(tok) and not (tok[j] == str(sn_expect + 1) and j + 1 < len(tok) and isint(tok[j + 1])): rest.append(tok[j]); j += 1
        rows.append(dict(sn=sn_expect, index_number=str(int(tok[k + 1])), list_name=' '.join(txt[:p - 1]) if p else ' '.join(txt), list_district=txt[p - 1] if p else '', province=txt[p] if p else '',
                         type_auto=' '.join(txt[p + 1:]) if p else '', list_lon=lon, list_lat=lat, list_elev_m=float(el) if re.fullmatch(r'\d+(\.\d+)?', el) else np.nan, status_remarks=' '.join(rest)))
        sn_expect += 1; k = j; continue
    k += 1
SL = pd.DataFrame(rows); print('parsed rows', len(SL), 'last SN', sn_expect - 1); assert len(SL) > 500
SL.to_csv(os.path.join(OUT, 'dhm_official_met_station_list_parsed.csv'), index=False, mode='x', encoding='utf-8-sig')
dup = SL[SL.index_number.duplicated(keep=False)]
inv = pd.read_csv(os.path.join(IN, 'dhm_1980_2022_station_inventory.csv'), dtype={'index_number': str}); inv['index_number'] = inv.index_number.str.lstrip('0')
SLu = SL.drop_duplicates('index_number', keep='first')
J = inv.merge(SLu, on='index_number', how='left')
pts, _ = read_basin_polygon(); poly = Path(pts)
g = np.load(os.path.join(P, '04_Processed_Data', 'd9_topology_verification', 'run_270m_fifo', 'grid_products.npz')); E, LO, LA = g['elev_m'], g['lon_c'], g['lat_c']


def dem(lon, lat):
    if not (LO.min() <= lon <= LO.max() and LA.min() <= lat <= LA.max()): return np.nan
    return float(E[int(np.abs(LA - lat).argmin()), int(np.abs(LO - lon).argmin())])


cls, dist, dm = [], [], []
for _, r in J.iterrows():
    if not np.isfinite(r.list_lon): cls.append('NO_COORDS'); dist.append(np.nan); dm.append(np.nan); continue
    ins = bool(poly.contains_point((r.list_lon, r.list_lat))); d = dist_to_boundary_km(r.list_lon, r.list_lat, pts)
    cls.append('IN_BASIN' if ins else ('NEAR_BOUNDARY' if d <= 10 else 'OUTSIDE')); dist.append(round(d if ins else -d, 2)); dm.append(dem(r.list_lon, r.list_lat))
J['basin_class'] = cls; J['signed_dist_to_edge_km'] = dist; J['dem270_elev_m'] = dm; J['list_minus_dem_m'] = J.list_elev_m - J.dem270_elev_m
J['coords_rounded'] = [(abs(a * 60 - round(a * 60)) < 1e-6 and abs(b * 60 - round(b * 60)) < 1e-6) if np.isfinite(a) else np.nan for a, b in zip(J.list_lon, J.list_lat)]
# compare with the earlier station master (DHM workbook coordinates)
sm = pd.read_csv(os.path.join(P, '04_Processed_Data', 'phase2a', 'station_master.csv')); sm['index_number'] = sm.index_numeric.astype(int).astype(str)
sm = sm[sm.rainfall_column_has_data.astype(str) == 'True']   # only the master rows that carry rainfall (resolves shared index numbers)
assert sm.index_number.is_unique
smf = sm[['index_number', 'station_uid', 'lat', 'lon', 'elevation_m']].rename(columns={'lat': 'master_lat', 'lon': 'master_lon', 'elevation_m': 'master_elev_m'})
J = J.merge(smf, on='index_number', how='left'); J = J.rename(columns={'master_lat': 'lat', 'master_lon': 'lon'})
J['master_vs_list_km'] = [haversine_m(a, b, c, d) / 1000 if np.isfinite(a) and np.isfinite(c) else np.nan for a, b, c, d in zip(J.lat, J.lon, J.list_lat, J.list_lon)]
J['dem_mismatch_gt300m'] = J.list_minus_dem_m.abs() > 300   # pre-results flag: excluded in elevation-mismatch sensitivity run
J['selected_primary'] =(J.basin_class == 'IN_BASIN') & (J.complete_years_2011_2022 >= 8)
J['selected_sensitivity_near_boundary'] = (J.basin_class == 'NEAR_BOUNDARY') & (J.complete_years_2011_2022 >= 8)
J.to_csv(os.path.join(OUT, 'station_selection_all271.csv'), index=False, mode='x', encoding='utf-8-sig')
show = ['index_number', 'name', 'list_district', 'list_elev_m', 'dem270_elev_m', 'basin_class', 'signed_dist_to_edge_km', 'complete_years_2011_2022', 'complete_years_1981_2010', 'coords_rounded', 'master_vs_list_km', 'status_remarks']
pd.set_option('display.width', 260); pd.set_option('display.max_columns', 30); pd.set_option('display.max_colwidth', 28)
print('parsed list rows', len(SL), 'dup index in list', dup.index_number.tolist())
print('file stations without list match', J[J.list_lon.isna()][['index_number', 'name']].values.tolist())
print(J[J.basin_class.isin(['IN_BASIN', 'NEAR_BOUNDARY'])].sort_values(['basin_class', 'list_elev_m'])[show].to_string())
print('selected primary', int(J.selected_primary.sum()), 'near-boundary sens', int(J.selected_sensitivity_near_boundary.sum()), 'primary with DEM flag', int((J.selected_primary & J.dem_mismatch_gt300m).sum()))
print(J[J.master_vs_list_km > 0.5][['index_number', 'name', 'master_vs_list_km', 'master_elev_m', 'list_elev_m', 'dem270_elev_m']].to_string())
# station list for the researcher's DHM data request (2023-2025): primary + near-boundary + 1981-2010-only candidates
req = J[(J.basin_class.isin(['IN_BASIN', 'NEAR_BOUNDARY'])) & ((J.complete_years_2011_2022 >= 8) | (J.complete_years_1981_2010 >= 20))].copy()
req['role'] = np.where(req.selected_primary, 'primary (in basin)', np.where(req.selected_sensitivity_near_boundary, 'sensitivity (near boundary)', 'long-record only (2011-2022 incomplete)'))
req = req.sort_values(['role', 'list_district', 'index_number'])[['role', 'index_number', 'name', 'list_district', 'list_lat', 'list_lon', 'list_elev_m', 'complete_years_1981_2010', 'complete_years_2011_2022', 'status_remarks', 'dem_mismatch_gt300m']]
req.to_csv(os.path.join(OUT, 'station_list_for_DHM_request_2023_2025.csv'), index=False, mode='x', encoding='utf-8-sig'); print(req.role.value_counts().to_dict())
