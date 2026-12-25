# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""(a) Catchment-mean CHIRPS v3 rnl precipitation for the six PROVISIONAL D9 station catchments (90 m DEM-derived; outlet = max-accumulation cell
within 1 km of the unmodified recorded coordinate), by overlap-area weighting of the 0.05-degree CHIRPS cells; daily, monthly and annual series for every year held (1981-2025);
(b) catchment-specific elevation-band areas (7 bands, lower edge inclusive) from the same 90 m block-mean DEM grid (DEM-only; native 30 m would differ slightly).
Original CHIRPS and discharge files are read-only. Nothing is bias-corrected. New files only (exclusive create).
Usage: python -I r4_catchment_chirps_and_bands.py <run_090m_folder> <new_output_folder>"""
import os
GANDAKI_ROOT = os.environ.get('GANDAKI_ROOT', os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data')))
import sys, os, csv, math, json, hashlib, datetime, glob
sys.dont_write_bytecode = True
import numpy as np
RUN = os.path.abspath(sys.argv[1]); OUT = os.path.abspath(sys.argv[2]); os.makedirs(OUT, exist_ok=False)
P = GANDAKI_ROOT; CH = os.path.join(P, '01_Raw_Data', '06_Public_Acquired', 'CHIRPS_v3_daily', 'rnl')
g = np.load(os.path.join(RUN, 'grid_products.npz')); bl = g['bitlabels']; lon = g['lon_c']; lat = g['lat_c']; cs = float(g['cell_deg']); ids = [str(x) for x in g['station_ids']]; z = g['elev_m'].astype(np.float64)
dy = math.radians(cs) * 6371.0088; arow = dy * dy * np.cos(np.radians(lat))
DHM = {'419.1': 10020, '438': 858, '439.7': 3774, '445': 4270, '447': 4110, '450': 31100}
LAB = ['B1 <500', 'B2 500-<1000', 'B3 1000-<1500', 'B4 1500-<2000', 'B5 2000-<3000', 'B6 3000-<4000', 'B7 >=4000']; EDG = [500, 1000, 1500, 2000, 3000, 4000]
ri = np.floor((60 - lat) / 0.05).astype(int) - 611; ci = np.floor((lon + 180) / 0.05).astype(int) - 5255
RI, CI = np.meshgrid(ri, ci, indexing='ij'); NR, NC = 45, 64
W = np.zeros((len(ids), NR * NC)); brow = []; wrows = []
for k, sid in enumerate(ids):
    m = (bl & (1 << k)) > 0; A = float(np.where(m, arow[:, None], 0).sum())
    assert RI[m].min() >= 0 and RI[m].max() < NR and CI[m].min() >= 0 and CI[m].max() < NC, f'{sid} outside CHIRPS box'
    w = np.zeros((NR, NC)); np.add.at(w, (RI[m], CI[m]), np.broadcast_to(arow[:, None], m.shape)[m]); W[k] = (w / w.sum()).ravel()
    for q in np.nonzero(W[k] > 0)[0]: wrows.append([sid, int(q // NC), int(q % NC), round(float(W[k][q]), 6)])
    b = np.digitize(z[m], EDG); ar = np.broadcast_to(arow[:, None], m.shape)[m]
    areas = [float(ar[b == q].sum()) for q in range(7)]
    brow.append([sid, round(A, 1), DHM[sid]] + [round(a, 1) for a in areas] + [round(100 * a / A, 2) for a in areas] + [round(float((z[m] * ar).sum() / ar.sum()), 0), round(float(z[m].min()), 0), round(float(z[m].max()), 0)])
    wrows_n = int((W[k] > 0).sum()); print(sid, 'area', round(A, 1), 'cells touched', wrows_n, 'cells >=1% weight', int((W[k] >= 0.01).sum()), 'max single-cell weight', round(float(W[k].max()), 3))
with open(os.path.join(OUT, 'catchment_elevation_band_areas_90m.csv'), 'x', newline='', encoding='utf-8-sig') as f:
    w_ = csv.writer(f); w_.writerow(['station', 'dem_area_km2', 'dhm_listed_area_km2'] + [f'area_km2_{l}' for l in LAB] + [f'pct_{l}' for l in LAB] + ['area_weighted_mean_elev_m', 'min_elev_m', 'max_elev_m']); w_.writerows(brow)
with open(os.path.join(OUT, 'chirps_cell_weights_by_catchment.csv'), 'x', newline='', encoding='utf-8-sig') as f:
    w_ = csv.writer(f); w_.writerow(['station', 'chirps_row_in_extraction_box', 'chirps_col_in_extraction_box', 'weight_fraction_of_catchment_area']); w_.writerows(wrows)
files = sorted(glob.glob(os.path.join(CH, 'chirps_v3_rnl_*_basinbox.npz'))); dates = []; vals = []; shas = {}
for fn in files:
    d = np.load(fn); a = d['precip_mm_day'].astype(np.float64); assert a.shape[1:] == (NR, NC) and np.isfinite(a).all()
    dates += list(d['dates']); vals.append(a.reshape(a.shape[0], -1) @ W.T)
    shas[os.path.basename(fn)] = hashlib.sha256(open(fn, 'rb').read()).hexdigest()[:16]
V = np.vstack(vals)
with open(os.path.join(OUT, 'catchment_mean_daily_precip_mm_chirps_v3_rnl.csv'), 'x', newline='', encoding='utf-8-sig') as f:
    w_ = csv.writer(f); w_.writerow(['date'] + ids)
    for d_, r in zip(dates, V): w_.writerow([d_] + [round(float(x), 3) for x in r])
ym = {}
for d_, r in zip(dates, V): ym.setdefault(d_[:7], []).append(r)
with open(os.path.join(OUT, 'catchment_mean_monthly_precip_mm.csv'), 'x', newline='', encoding='utf-8-sig') as f:
    w_ = csv.writer(f); w_.writerow(['year_month', 'n_days'] + ids)
    for k_, rr in sorted(ym.items()): w_.writerow([k_, len(rr)] + [round(float(x), 2) for x in np.sum(rr, axis=0)])
ya = {}
for k_, rr in ym.items(): ya.setdefault(k_[:4], []).append((len(rr), np.sum(rr, axis=0)))
with open(os.path.join(OUT, 'catchment_mean_annual_precip_mm.csv'), 'x', newline='', encoding='utf-8-sig') as f:
    w_ = csv.writer(f); w_.writerow(['year', 'n_days'] + ids)
    for y, lst in sorted(ya.items()): w_.writerow([y, sum(n for n, _ in lst)] + [round(float(x), 1) for x in np.sum([s for _, s in lst], axis=0)])
json.dump(dict(script='r4_catchment_chirps_and_bands.py', run_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(), catchments='provisional D9 90 m DEM-derived (run_090m_fifo)', weights='overlap area (latitude-corrected 90 m cells onto 0.05 deg CHIRPS cells)',
               n_days=len(dates), first=dates[0], last=dates[-1], chirps_file_sha256_prefix=shas, note='no bias correction; CHIRPS daily are redistributed pentad totals, not independent daily observations'), open(os.path.join(OUT, 'run_record.json'), 'x'), indent=1)
print('days', len(dates), dates[0], dates[-1]); print('annual 2011-2019 means', {s: round(float(np.mean([r[i] for y, lst in ya.items() if 2011 <= int(y) <= 2019 for r in [np.sum([s_ for _, s_ in lst], axis=0)]])), 0) for i, s in enumerate(ids)})
