# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""Full-DEM elevation-band areas inside the project basin polygon. Read-only on the DEM and polygon.
Every native 1 arc-second pixel whose CENTRE lies inside the polygon is counted (even-odd scan-line test, exact for the stored vertices). Pixel area is the spherical
quadrilateral area R^2 * dlon * (sin lat2 - sin lat1), R = 6371.0088 km. Band rule: lower edge included, upper edge excluded (lower-inclusive convention).
Outputs (new folder, exclusive create): band_areas_full_dem.csv, hypsometry_100m_bins.csv, comparison_with_phase2c_sample.csv, run_record.json.
Usage: python -I r1_dem_band_areas_full.py <new_output_folder>"""
import os
GANDAKI_ROOT = os.environ.get('GANDAKI_ROOT', os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data')))
import sys, io, os, math, struct, csv, json, time, hashlib, datetime
sys.dont_write_bytecode = True
import numpy as np
from PIL import Image
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p2a_common import read_basin_polygon
Image.MAX_IMAGE_PIXELS = None
OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False); T0 = time.time()
DEM = os.path.join(GANDAKI_ROOT, '01_Raw_Data', '05_Other_Data', 'gandaki_dem.tif')
P2C = os.path.join(GANDAKI_ROOT, '04_Processed_Data', 'phase2c', 'elevation_band_summary.csv')
im = Image.open(DEM); W0, H0 = im.size; offs = im.tag_v2[324]; cnts = im.tag_v2[325]; ox, oy = im.tag_v2[33922][3], im.tag_v2[33922][4]; px = im.tag_v2[33550][0]
TW = 256; tpr = math.ceil(W0 / TW); fh = open(DEM, 'rb'); R = 6371.0088
pts, nparts = read_basin_polygon(); assert nparts == 1
x1, y1, x2, y2 = pts[:-1, 0], pts[:-1, 1], pts[1:, 0], pts[1:, 1]


def tile(ti, tj):
    i = tj * tpr + ti; fh.seek(offs[i]); data = fh.read(cnts[i])
    S = lambda v: struct.pack('<H', v) + b'\x00\x00'; L = lambda v: struct.pack('<I', v)
    ent = [(256, 3, 1, S(TW)), (257, 3, 1, S(TW)), (258, 3, 1, S(16)), (259, 3, 1, S(5)), (262, 3, 1, S(1)), (277, 3, 1, S(1)), (322, 3, 1, S(TW)), (323, 3, 1, S(TW)), (324, 4, 1, L(0)), (325, 4, 1, L(len(data))), (339, 3, 1, S(2))]
    dpos = 8 + 2 + len(ent) * 12 + 4
    ent = [(t, ty, c, (L(dpos) if t == 324 else v)) for t, ty, c, v in ent]
    t = bytearray(b'II*\x00' + L(8) + struct.pack('<H', len(ent)))
    for tag, typ, c, v in ent: t += struct.pack('<HHI', tag, typ, c) + v
    t += L(0) + data
    return np.array(Image.open(io.BytesIO(bytes(t)))).astype(np.int16)


c_lo = int((pts[:, 0].min() - ox) / px) - 2; c_hi = int((pts[:, 0].max() - ox) / px) + 3
r_lo = int((oy - pts[:, 1].max()) / px) - 2; r_hi = int((oy - pts[:, 1].min()) / px) + 3
EDGES = [-1e9, 500, 1000, 1500, 2000, 3000, 4000, 1e9]; NB = 7
band_area = np.zeros(NB); band_n = np.zeros(NB, np.int64); band_zsum = np.zeros(NB); band_zmin = np.full(NB, 1e9); band_zmax = np.full(NB, -1e9)
bins100 = np.zeros(100); total_n = 0; nodata_in = 0
t_lo, t_hi = c_lo // TW, c_hi // TW
for tj in range(r_lo // TW, r_hi // TW + 1):
    strip = np.hstack([tile(ti, tj) for ti in range(t_lo, t_hi + 1)])  # rows tj*TW..+TW-1, cols t_lo*TW..
    cbase = t_lo * TW; ncol = strip.shape[1]
    lon_c = ox + (cbase + np.arange(ncol) + 0.5) * px
    for k in range(TW):
        r = tj * TW + k
        if r < r_lo or r > r_hi or r >= H0: continue
        lat = oy - (r + 0.5) * px
        m = (y1 <= lat) != (y2 <= lat)
        if not m.any(): continue
        xs = np.sort(x1[m] + (lat - y1[m]) * (x2[m] - x1[m]) / (y2[m] - y1[m]))
        inside = (np.searchsorted(xs, lon_c) % 2) == 1
        if not inside.any(): continue
        z = strip[k][inside].astype(np.int32)
        nodata_in += int((z == -32768).sum()); z = z[z != -32768]
        lat1 = oy - r * px; lat2 = oy - (r + 1) * px
        a = R * R * math.radians(px) * abs(math.sin(math.radians(lat1)) - math.sin(math.radians(lat2)))
        b = np.digitize(z, EDGES[1:-1])  # lower edge inclusive
        for q in range(NB):
            s = b == q
            if s.any():
                n = int(s.sum()); band_n[q] += n; band_area[q] += n * a; band_zsum[q] += float(z[s].sum()); band_zmin[q] = min(band_zmin[q], float(z[s].min())); band_zmax[q] = max(band_zmax[q], float(z[s].max()))
        h = np.clip(z // 100, 0, 99); bins100 += np.bincount(h, minlength=100)[:100] * a
        total_n += len(z)
    print(f'strip {tj} done {time.time() - T0:.0f}s', flush=True)
tot = band_area.sum(); LAB = ['B1 <500', 'B2 500-<1000', 'B3 1000-<1500', 'B4 1500-<2000', 'B5 2000-<3000', 'B6 3000-<4000', 'B7 >=4000']
EQ = 32010.9  # equal-area polygon area check (km2)
with open(os.path.join(OUT, 'band_areas_full_dem.csv'), 'x', newline='', encoding='utf-8-sig') as f:
    w = csv.writer(f); w.writerow(['band', 'pixels', 'area_km2_spherical_pixels', 'percent_of_polygon', 'area_km2_scaled_to_equal_area_polygon', 'mean_elev_m', 'min_elev_m', 'max_elev_m'])
    for q in range(NB):
        w.writerow([LAB[q], band_n[q], round(band_area[q], 2), round(100 * band_area[q] / tot, 3), round(band_area[q] * EQ / tot, 2), round(band_zsum[q] / max(band_n[q], 1), 1), band_zmin[q], band_zmax[q]])
    w.writerow(['TOTAL', int(band_n.sum()), round(tot, 2), 100.0, round(EQ, 2), '', '', ''])
with open(os.path.join(OUT, 'hypsometry_100m_bins.csv'), 'x', newline='', encoding='utf-8-sig') as f:
    w = csv.writer(f); w.writerow(['elev_bin_lower_m (last bin = >=9900)', 'area_km2_spherical_pixels']); [w.writerow([i * 100, round(v, 2)]) for i, v in enumerate(bins100)]
p2c = {r['band_id']: r for r in csv.DictReader(open(P2C, encoding='utf-8-sig'))} if os.path.exists(P2C) else {}
with open(os.path.join(OUT, 'comparison_with_phase2c_sample.csv'), 'x', newline='', encoding='utf-8-sig') as f:
    w = csv.writer(f); w.writerow(['band', 'phase2c_sample_area_km2', 'full_dem_scaled_area_km2', 'difference_km2', 'difference_percent_of_full'])
    for q in range(NB):
        key = f'B{q + 1}'; s = None
        for kk, v in p2c.items():
            for col in v:
                if 'area' in col.lower() and 'km' in col.lower(): s = float(v[col]); break
        s = float(p2c[key][[c for c in p2c[key] if 'area' in c.lower() and 'km' in c.lower()][0]]) if key in p2c else None
        full = band_area[q] * EQ / tot
        w.writerow([LAB[q], s if s is not None else '', round(full, 2), round(full - s, 2) if s is not None else '', round(100 * (full - s) / full, 3) if s is not None else ''])
sha = hashlib.sha256(open(DEM, 'rb').read()).hexdigest()
json.dump(dict(script='r1_dem_band_areas_full.py', run_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(), dem=DEM, dem_sha256=sha, polygon_vertices=int(len(pts)), pixels_inside=int(total_n), nodata_pixels_inside=nodata_in,
               spherical_total_km2=round(tot, 2), equal_area_reference_km2=EQ, runtime_s=round(time.time() - T0), method='pixel-centre even-odd scan-line; spherical pixel area; lower-inclusive bands'), open(os.path.join(OUT, 'run_record.json'), 'x'), indent=1)
print('total spherical km2', round(tot, 1), 'pixels', total_n, 'nodata', nodata_in)
for q in range(NB): print(LAB[q], round(band_area[q] * EQ / tot, 1), round(100 * band_area[q] / tot, 2))
