# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""Expanded-network data access module, drop-in replacement for precip_data (same names: S16 = primary IN_BASIN set, S17 = primary +
NEAR_BOUNDARY sensitivity set, sm, rep, OBS, FLAGS, FLAGSET, CUBE, IDX, Y0, Y1, SEAS, PD, cell_rc, edge_km, product_series, build).
Source: DHM 1980-2022 file via r27 long table; coordinates from the official DHM list (r28) with workbook coordinates for 806/833; QC v2 rules R01-R03 recomputed
(flag only; R02 percentile over the full 1980-2022 record). Period from env GX_PERIOD='Y0-Y1' (default 2011-2022);
optional env GX_SET='primary' (default) or 'long' (stations with >= 20 complete years 1981-2010, any basin class IN_BASIN). All inputs read-only."""
import os
GANDAKI_ROOT = os.environ.get('GANDAKI_ROOT', os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data')))
import math, os
import numpy as np, pandas as pd
P = GANDAKI_ROOT; CH = os.path.join(P, '01_Raw_Data', '06_Public_Acquired', 'CHIRPS_v3_daily', 'rnl'); PD = os.path.join(P, '04_Processed_Data')
EXT = os.path.join(PD, 'dhm_1980_2022_extract'); SEL = os.path.join(PD, 'station_selection')
Y0, Y1 = [int(x) for x in os.environ.get('GX_PERIOD', '2011-2022').split('-')]
SEAS = {12: 'DJF', 1: 'DJF', 2: 'DJF', 3: 'MAM', 4: 'MAM', 5: 'MAM', 6: 'JJAS', 7: 'JJAS', 8: 'JJAS', 9: 'JJAS', 10: 'ON', 11: 'ON'}
A2 = {'806', '833'}   # conflicting DHM coordinates: workbook set used (agrees with DEM)
sel = pd.read_csv(os.path.join(SEL, 'station_selection_all271.csv'), dtype={'index_number': str})
uid = lambda i: 'X%04d' % int(i)
sel['station_uid'] = sel.index_number.map(uid); sel = sel.set_index('station_uid')
use_master = sel.index_number.isin(A2)
sel['lat_used'] = np.where(use_master, sel.lat, sel.list_lat); sel['lon_used'] = np.where(use_master, sel.lon, sel.list_lon); sel['elev_used'] = np.where(use_master, sel.master_elev_m, sel.list_elev_m)
sel.loc[use_master, 'dem_mismatch_gt300m'] = False   # workbook coordinates used for 806/833 (agree with DEM: 3857 vs 3859 m; 3059 vs 3058 m)
sel['coord_source'] =np.where(use_master, 'DHM workbook (A2)', 'DHM official list')
if os.environ.get('GX_SET', 'primary') == 'long':
    S16 = list(sel.index[(sel.basin_class == 'IN_BASIN') & (sel.complete_years_1981_2010 >= 20)]); S17 = S16
else:
    S16 = list(sel.index[sel.selected_primary]); S17 = S16 + list(sel.index[sel.selected_sensitivity_near_boundary])
ALLS = sorted(set(S17))
sm = pd.DataFrame(dict(name=sel.name, lat=sel.lat_used, lon=sel.lon_used, elevation_m=sel.elev_used, district=sel.list_district, index_raw=sel.index_number, coord_source=sel.coord_source, dem_flag=sel.dem_mismatch_gt300m)).loc[ALLS]
# ---- observations and QC (flag only)
_L = pd.read_csv(os.path.join(EXT, 'dhm_1980_2022_daily_long.csv'), dtype={'index_number': str}, parse_dates=['date'])
_L['station_uid'] = _L.index_number.map(uid); _L = _L[_L.station_uid.isin(ALLS)]
OBS = {s: g.set_index('date').value_mm.sort_index() for s, g in _L.groupby('station_uid')}
fl = []
for s, v in OBS.items():
    wet = v[v >= 1.0]; p = float(np.percentile(wet, 99.9)) if len(wet) >= 50 else np.nan
    for d in v.index[v >= 200.0]: fl.append((s, d, 'R01_RAIN_GE_200MM'))
    if np.isfinite(p):
        for d in v.index[v > 2 * p]: fl.append((s, d, 'R02_RAIN_GT_2X_P99.9_WETDAY'))
    full = v.asfreq('D'); same = (full == full.shift(1)) & (full >= 20.0) & full.notna()
    idx = set(full.index[same]) | set(full.index[same.shift(-1, fill_value=False)])
    for d in sorted(idx): fl.append((s, d, 'R03_RAIN_REPEATED_IDENTICAL'))
FLAGS = pd.DataFrame(fl, columns=['station_uid', 'date', 'flag_code'])
FLAGSET = {c: set(zip(g.station_uid, g.date)) for c, g in FLAGS.groupby(FLAGS.flag_code.str[:3])}; FLAGSET['ALL'] = set(zip(FLAGS.station_uid, FLAGS.date))
# ---- CHIRPS
_arr = []; _d = []
for y in range(max(Y0 - 1, 1981), Y1 + 1):
    z = np.load(os.path.join(CH, f'chirps_v3_rnl_{y}_basinbox.npz')); _arr.append(z['precip_mm_day'].astype(np.float64)); _d += list(pd.to_datetime(z['dates']))
CUBE = np.concatenate(_arr, axis=0); IDX = pd.DatetimeIndex(_d); NR, NC = CUBE.shape[1:]


def cell_rc(s, dlat=0.0, dlon=0.0):
    la, lo = sm.loc[s, 'lat'] + dlat, sm.loc[s, 'lon'] + dlon
    return int(math.floor((60 - la) / 0.05)) - 611, int(math.floor((lo + 180) / 0.05)) - 5255


def edge_km(s):
    la, lo = sm.loc[s, 'lat'], sm.loc[s, 'lon']; u = (60 - la) / 0.05; u -= math.floor(u); v = (lo + 180) / 0.05; v -= math.floor(v)
    kn, ks = u * 0.05 * 111.2, (1 - u) * 0.05 * 111.2; kw, ke = v * 0.05 * 111.2 * math.cos(math.radians(la)), (1 - v) * 0.05 * 111.2 * math.cos(math.radians(la))
    return dict(km_to_N_edge=kn, km_to_S_edge=ks, km_to_W_edge=kw, km_to_E_edge=ke, min_km_to_any_edge=min(kn, ks, kw, ke))


# ---- representativeness summary table
_g = np.load(os.path.join(PD, 'd9_topology_verification', 'run_270m_fifo', 'grid_products.npz')); _E = _g['elev_m'].astype(float); _LO = _g['lon_c']; _LA = _g['lat_c']; _BL = _g['bitlabels']; _IDS = [str(x) for x in _g['station_ids']]
BANDS = [(500, 'B1'), (1000, 'B2'), (1500, 'B3'), (2000, 'B4'), (3000, 'B5'), (4000, 'B6'), (1e9, 'B7')]
rr = []
for s in ALLS:
    la, lo, el = sm.loc[s, 'lat'], sm.loc[s, 'lon'], sm.loc[s, 'elevation_m']; i, j = cell_rc(s)
    clat0, clon0 = 60 - (i + 611 + 1) * 0.05, -180 + (j + 5255) * 0.05
    mi = (_LA >= clat0) & (_LA < clat0 + 0.05); mj = (_LO >= clon0) & (_LO < clon0 + 0.05); sub = _E[np.ix_(mi, mj)]; sub = sub[np.isfinite(sub) & (sub > -1000)]
    cm = float(sub.mean()) if sub.size else np.nan
    pi, pj = int(np.abs(_LA - la).argmin()), int(np.abs(_LO - lo).argmin()); b = int(_BL[pi, pj])
    v = OBS[s]; v = v[(v.index.year >= Y0) & (v.index.year <= Y1)]
    rr.append(dict(station_uid=s, name=sm.loc[s, 'name'], lat=la, lon=lo, metadata_elev_m=el, basin_class=sel.loc[s, 'basin_class'], band_by_metadata_elev=next(n for t, n in BANDS if el < t),
                   chirps_cell_row=i, chirps_cell_col=j, chirps_cell_mean_dem_elev_m=round(cm, 0), station_minus_cell_mean_elev_m=round(el - cm, 0),
                   in_D9_catchments=';'.join(_IDS[k] for k in range(len(_IDS)) if b >> k & 1) or np.nan, precip_24h_valid_days_total=int(v.notna().sum())))
rep = pd.DataFrame(rr).set_index('station_uid')


def product_series(s, mode='cell', di=0, dj=0, lag=0):
    i, j = cell_rc(s)
    if mode == 'cell':
        ii, jj = i + di, j + dj
        if not (0 <= ii < NR and 0 <= jj < NC): return None
        ser = CUBE[:, ii, jj]
    elif mode == 'mean3': ser = CUBE[:, max(i - 1, 0):i + 2, max(j - 1, 0):j + 2].mean(axis=(1, 2))
    elif mode == 'bilinear':
        la, lo = sm.loc[s, 'lat'], sm.loc[s, 'lon']; fi = (60 - la) / 0.05 - 611 - 0.5; fj = (lo + 180) / 0.05 - 5255 - 0.5; i0, j0 = int(math.floor(fi)), int(math.floor(fj)); a, b = fi - i0, fj - j0
        ser = (1 - a) * (1 - b) * CUBE[:, i0, j0] + (1 - a) * b * CUBE[:, i0, j0 + 1] + a * (1 - b) * CUBE[:, i0 + 1, j0] + a * b * CUBE[:, i0 + 1, j0 + 1]
    c = pd.Series(ser, index=IDX); c.index = c.index - pd.Timedelta(days=lag); return c


def build(s, mask='ALL', **kw):
    """mask: 'ALL' (all QC flags masked = primary), 'NONE', 'R01'/'R02'/'R03'."""
    c = product_series(s, **kw)
    if c is None: return None
    g = OBS[s].dropna(); g = g[(g.index.year >= Y0) & (g.index.year <= Y1)]
    if mask != 'NONE':
        fs = FLAGSET.get(mask, set()); g = g[[(s, d) not in fs for d in g.index]]
    df = pd.concat([g.rename('obs'), c.rename('pr')], axis=1, join='inner').dropna(); df['season'] = [SEAS[m] for m in df.index.month]; return df
