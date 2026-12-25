# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""DEM-based drainage topology of the six DHM discharge stations (read-only; no station coordinate is changed, no discharge value is read).
Method:
 1. read the project DEM (gandaki_dem.tif, 1 arc-second, WGS84, int16) for a window around the basin, tile by tile (no full-file load);
 2. block-average to FACT x FACT cells (FACT 3 = 3 arc-second, about 90 m; FACT 9 = about 270 m);
 3. Priority-Flood depression filling with flow directions (Barnes, Lehman and Mulla 2014, as a pure-Python implementation): the pop order is a valid
    downstream-to-upstream order; D8 steepest descent on the filled surface is used where a strictly lower neighbour exists, the Priority-Flood parent pointer elsewhere;
 4. flow accumulation in km2 (cell area varies with latitude);
 5. for each station: the raw coordinate cell, and candidate outlet cells = maximum-accumulation cell within several radii of the unmodified DHM coordinate
    (a computational sensitivity device; the recorded station coordinates are NOT altered);
 6. catchment delineation by downstream-station bit labels, pairwise confluences, and downstream paths.
Usage: python -I d9_flow_model.py <FACT 3|9> <new_output_folder>"""
import os
GANDAKI_ROOT = os.environ.get('GANDAKI_ROOT', os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data')))
import sys, os, io, math, struct, json, csv, heapq, time, array
sys.dont_write_bytecode = True
import numpy as np
from PIL import Image
Image.MAX_IMAGE_PIXELS = None
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p2a_common import read_basin_polygon
from matplotlib.path import Path
FACT = int(sys.argv[1]); OUT = os.path.abspath(sys.argv[2]); os.makedirs(OUT, exist_ok=False)
TIEBREAK = sys.argv[3] if len(sys.argv) > 3 else 'fifo'          # order in which equal-elevation cells are popped (flats and filled depressions): fifo (default) or lifo (sensitivity test)
REFCSV = os.path.join(GANDAKI_ROOT, '04_Processed_Data', 'd9_topology_verification', 'reference', 'dhm_published_station_list_2019_rows_in_study_window.csv')
T0 = time.time(); log = lambda *a: print(f'[{time.time() - T0:7.1f}s]', *a, flush=True)
RAW = os.path.join(GANDAKI_ROOT, '01_Raw_Data')
DEM = os.path.join(RAW, '05_Other_Data', 'gandaki_dem.tif')
STN = [  # id, label, lat deg, lon deg (unmodified, from the DHM published list in station_metadata_table.csv), DHM drainage km2, official elevation m
    ('419.1', 'Kali Gandaki at Ansing', 27 + 53 / 60 + 5 / 3600, 83 + 47 / 60 + 42 / 3600, 10020, 351),
    ('438', 'Madi at Shisaghat', 28 + 6 / 60, 84 + 14 / 60, 858, 457),
    ('439.7', 'Marsyangdi at Bimalnagar', 27 + 57 / 60, 84 + 25 / 60 + 48 / 3600, 3774, 354),
    ('445', 'Budhi Gandaki at Arughat', 28 + 2 / 60 + 37 / 3600, 84 + 48 / 60 + 59 / 3600, 4270, 485),
    ('447', 'Trishuli at Betrawati', 27 + 58 / 60 + 8 / 3600, 85 + 11 / 60, 4110, 600),
    ('450', 'Narayani at Devghat', 27 + 42 / 60 + 30 / 3600, 84 + 25 / 60 + 50 / 3600, 31100, 180)]
RADII = [0.3, 0.6, 1.0, 2.0, 3.0]; PRIMARY_R = 1.0

# ---------------- 1. DEM window ----------------
im = Image.open(DEM); W0, H0 = im.size; offs = im.tag_v2[324]; cnts = im.tag_v2[325]; ox, oy = im.tag_v2[33922][3], im.tag_v2[33922][4]; px = im.tag_v2[33550][0]; NODATA = int(float(im.tag_v2[42113]))
TW = 256; tpr = math.ceil(W0 / TW); fh = open(DEM, 'rb')


def tile(ti, tj):
    i = tj * tpr + ti; fh.seek(offs[i]); data = fh.read(cnts[i])
    S = lambda v: struct.pack('<H', v) + b'\x00\x00'; L = lambda v: struct.pack('<I', v)
    ent = [(256, 3, 1, S(TW)), (257, 3, 1, S(TW)), (258, 3, 1, S(16)), (259, 3, 1, S(5)), (262, 3, 1, S(1)), (277, 3, 1, S(1)), (322, 3, 1, S(TW)), (323, 3, 1, S(TW)), (324, 4, 1, L(0)), (325, 4, 1, L(len(data))), (339, 3, 1, S(2))]
    hdr = 8; dpos = hdr + 2 + len(ent) * 12 + 4
    ent = [(t, ty, c, (L(dpos) if t == 324 else v)) for t, ty, c, v in ent]
    t = bytearray(b'II*\x00' + L(hdr) + struct.pack('<H', len(ent)))
    for tag, typ, c, v in ent: t += struct.pack('<HHI', tag, typ, c) + v
    t += L(0) + data
    return np.array(Image.open(io.BytesIO(bytes(t)))).astype(np.int16)


LON0, LON1, LAT0, LAT1 = 82.80, 85.90, 27.25, 29.45
c0 = int((LON0 - ox) / px); r0 = int((oy - LAT1) / px); nC = int((LON1 - LON0) / px) // 9 * 9; nR = int((LAT1 - LAT0) / px) // 9 * 9
dem = np.empty((nR, nC), np.int16)
for tj in range(r0 // TW, (r0 + nR - 1) // TW + 1):
    for ti in range(c0 // TW, (c0 + nC - 1) // TW + 1):
        a = tile(ti, tj); ya, xa = tj * TW, ti * TW
        ry0, ry1 = max(r0, ya), min(r0 + nR, ya + TW); rx0, rx1 = max(c0, xa), min(c0 + nC, xa + TW)
        dem[ry0 - r0:ry1 - r0, rx0 - c0:rx1 - c0] = a[ry0 - ya:ry1 - ya, rx0 - xa:rx1 - xa]
n_nodata = int((dem == NODATA).sum()); log('DEM window', dem.shape, 'nodata cells', n_nodata, 'min/max', int(dem[dem != NODATA].min()), int(dem.max()))
oxw = ox + c0 * px; oyw = oy - r0 * px                       # window upper-left corner (lon, lat)
if n_nodata: dem[dem == NODATA] = dem[dem != NODATA].min() - 1

# ---------------- 2. block average ----------------
H, W = nR // FACT, nC // FACT; zz = np.empty((H, W), np.float32)
for a in range(0, H, 200):
    b = min(H, a + 200); blk = dem[a * FACT:b * FACT].astype(np.float32).reshape(b - a, FACT, W, FACT); zz[a:b] = blk.mean(axis=(1, 3))
del dem
cs = px * FACT                                                # coarse cell size, degrees
lat_c = oyw - (np.arange(H) + 0.5) * cs; lon_c = oxw + (np.arange(W) + 0.5) * cs
dy_km = np.radians(cs) * 6371.0088; dx_km = dy_km * np.cos(np.radians(lat_c))             # per row
area_row = dx_km * dy_km
log('coarse grid', H, W, 'cell ~', round(dy_km * 1000), 'm')

# ---------------- 3. Priority-Flood with parents (padded grid) ----------------
Hp, Wp = H + 2, W + 2; N = Hp * Wp
z10 = np.full((Hp, Wp), 10 ** 6, np.int32); z10[1:-1, 1:-1] = np.rint(zz * 10).astype(np.int32)
zf = array.array('i', z10.ravel().tolist()); vis = bytearray(N)
vis[:Wp] = b'\x01' * Wp; vis[N - Wp:] = b'\x01' * Wp
for r in range(Hp): vis[r * Wp] = 1; vis[r * Wp + Wp - 1] = 1
parent = array.array('i', [-1]) * N; order = array.array('i'); idxof = array.array('i'); heap = []; SH = 25; MASK = (1 << SH) - 1; cnt = 0
FIFO = TIEBREAK == 'fifo'
for j in range(1, W + 1):
    for i in (1, H):
        n = i * Wp + j
        if not vis[n]: vis[n] = 1; heap.append((zf[n] << SH) | (cnt if FIFO else MASK - cnt)); idxof.append(n); cnt += 1
for i in range(1, H + 1):
    for j in (1, W):
        n = i * Wp + j
        if not vis[n]: vis[n] = 1; heap.append((zf[n] << SH) | (cnt if FIFO else MASK - cnt)); idxof.append(n); cnt += 1
heapq.heapify(heap)
nb = (-Wp - 1, -Wp, -Wp + 1, -1, 1, Wp - 1, Wp, Wp + 1)
hpop = heapq.heappop; hpush = heapq.heappush
while heap:
    key = hpop(heap); q = key & MASK; c = idxof[q if FIFO else MASK - q]; zc = key >> SH; order.append(c)
    for d in nb:
        n = c + d
        if not vis[n]:
            vis[n] = 1; parent[n] = c; zn = zf[n]
            if zn < zc: zn = zc; zf[n] = zc
            hpush(heap, (zn << SH) | (cnt if FIFO else MASK - cnt)); idxof.append(n); cnt += 1
log('priority-flood done, cells', len(order))
del idxof, heap
filled = np.frombuffer(zf, dtype=np.int32).reshape(Hp, Wp).astype(np.float32) / 10.0
raised = float((filled[1:-1, 1:-1] - zz).clip(0).sum() / 1)
n_raised = int(((filled[1:-1, 1:-1] - zz) > 0.05).sum())
log('cells raised by filling', n_raised, 'max raise m', float((filled[1:-1, 1:-1] - zz).max()))
_rz = (filled[1:-1, 1:-1] - zz); _top = np.argsort(_rz.ravel())[::-1][:8]
raise_diag = dict(n_gt_50m=int((_rz > 50).sum()), n_gt_500m=int((_rz > 500).sum()), n_gt_2000m=int((_rz > 2000).sum()),
                  top_cells=[(round(float(oxw + (int(q) % W + .5) * cs), 4), round(float(oyw - (int(q) // W + .5) * cs), 4), round(float(zz.ravel()[q]), 0), round(float(_rz.ravel()[q]), 0)) for q in _top])
log('fill diagnostics', raise_diag)

# ---------------- 4. D8 on the filled surface; parent pointer where no strictly lower neighbour ----------------
rowdist = np.concatenate([[dx_km[0]], dx_km, [dx_km[-1]]])   # padded rows
best = np.zeros((H, W), np.float32); bestd = np.full((H, W), -1, np.int8)
center = filled[1:-1, 1:-1]
for k, (di, dj) in enumerate([(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]):
    nbz = filled[1 + di:1 + di + H, 1 + dj:1 + dj + W]
    dist = np.sqrt((dj * dx_km[:, None]) ** 2 + (di * dy_km) ** 2)
    slope = (center - nbz) / dist
    m = (slope > best) & (nbz < center)
    best = np.where(m, slope, best); bestd = np.where(m, k, bestd)
tgt = np.array(parent, dtype=np.int32).reshape(Hp, Wp)
ii, jj = np.meshgrid(np.arange(1, H + 1), np.arange(1, W + 1), indexing='ij')
flat = (ii * Wp + jj).astype(np.int32); nbarr = np.array(nb, np.int32)
has = bestd >= 0
tg_inner = tgt[1:-1, 1:-1].copy(); tg_inner[has] = flat[has] + nbarr[bestd[has]]
tgt[1:-1, 1:-1] = tg_inner
tgt_arr = array.array('i', tgt.ravel().tolist())
log('flow directions set; cells using parent pointer (flats/filled):', int((~has).sum()))

# ---------------- 5. accumulation (km2) ----------------
acc = array.array('d', [0.0]) * N
areap = np.zeros((Hp, Wp)); areap[1:-1, 1:-1] = area_row[:, None]
acc = array.array('d', areap.ravel().tolist())
for c in reversed(order):
    t = tgt_arr[c]
    if t >= 0: acc[t] += acc[c]
accn = np.frombuffer(acc, dtype=np.float64).reshape(Hp, Wp)[1:-1, 1:-1].copy()
log('accumulation done; max', float(accn.max()))

# ---------------- 6. stations ----------------
def cell_of(lon, lat): return int((oyw - lat) / cs), int((lon - oxw) / cs)


def km_xy(lat0, lon0, lat, lon): return ((lon - lon0) * 111.320 * math.cos(math.radians(lat0)), (lat - lat0) * 110.574)


def zraw(i, j): return float(zz[i, j])


S = {}   # per station: raw cell and candidate cells
for sid, lab, lat, lon, A, el in STN:
    i0, j0 = cell_of(lon, lat); S[sid] = dict(label=lab, lat=lat, lon=lon, dhm=A, elev=el, raw=(i0, j0), cand={})
    rad = int(3.2 / (dy_km)) + 2
    ia, ib = max(0, i0 - rad), min(H, i0 + rad + 1); ja, jb = max(0, j0 - rad), min(W, j0 + rad + 1)
    sub = accn[ia:ib, ja:jb]; ci = np.arange(ia, ib)[:, None]; cj = np.arange(ja, jb)[None, :]
    la = oyw - (ci + 0.5) * cs; lo = oxw + (cj + 0.5) * cs
    dxk = (lo - lon) * 111.320 * math.cos(math.radians(lat)); dyk = (la - lat) * 110.574; dk = np.sqrt(dxk ** 2 + dyk ** 2)
    for R in RADII:
        m = dk <= max(R, dy_km * 0.75)
        s2 = np.where(m, sub, -1); k = np.unravel_index(np.argmax(s2), s2.shape); i, j = ia + k[0], ja + k[1]
        S[sid]['cand'][R] = (i, j, float(dk[k]))
primary = {sid: S[sid]['cand'][PRIMARY_R][:2] for sid in S}
pcell = {sid: (primary[sid][0] + 1) * Wp + primary[sid][1] + 1 for sid in S}
# bit labels: stations on each cell's downstream path
bits = bytearray(N); sb = bytearray(N)
sids = [s[0] for s in STN]
for k, sid in enumerate(sids): sb[pcell[sid]] |= (1 << k)
for c in order:
    t = tgt_arr[c]
    bits[c] = (bits[t] if t >= 0 else 0) | sb[c]
bitgrid = np.frombuffer(bits, dtype=np.uint8).reshape(Hp, Wp)[1:-1, 1:-1].copy()
log('labels done')

# catchment masks and stats for the primary outlets (cells whose downstream path includes the station)
polyb, _ = read_basin_polygon(); pbasin = Path(polyb)


def nepal_rings():
    d = open(os.path.join(RAW, '05_Other_Data', 'Nepal_Boundary', 'Nepal.shp'), 'rb').read(); rings = []
    off = 100
    while off < len(d):
        clen, = struct.unpack('>i', d[off + 4:off + 8]); rec = d[off + 8:off + 8 + clen * 2]; off += 8 + clen * 2
        if struct.unpack('<i', rec[:4])[0] != 5: continue
        nparts, npts = struct.unpack('<ii', rec[36:44]); parts = list(struct.unpack('<%di' % nparts, rec[44:44 + 4 * nparts])) + [npts]
        pts = np.array(struct.unpack('<%dd' % (2 * npts), rec[44 + 4 * nparts:44 + 4 * nparts + 16 * npts])).reshape(-1, 2)
        rings += [pts[parts[q]:parts[q + 1]] for q in range(nparts)]
    return rings


NR_ = nepal_rings()
rows_c = []
for k, sid in enumerate(sids):
    msk = (bitgrid & (1 << k)) > 0; ij = np.argwhere(msk)
    area = float(area_row[ij[:, 0]].sum()); ib0, ib1 = ij[:, 0].min(), ij[:, 0].max(); jb0, jb1 = ij[:, 1].min(), ij[:, 1].max()
    edge = bool(ib0 <= 1 or jb0 <= 1 or ib1 >= H - 2 or jb1 >= W - 2)
    sub = ij[::max(1, len(ij) // 20000)]; pts = np.c_[lon_c[sub[:, 1]], lat_c[sub[:, 0]]]
    inb = float(pbasin.contains_points(pts).mean())
    inn = np.zeros(len(pts), bool)
    for r in NR_: inn ^= Path(r).contains_points(pts)
    rows_c.append([sid, S[sid]['label'], S[sid]['dhm'], round(area, 1), round(area / S[sid]['dhm'], 3), len(ij), round(float(zz[msk].mean()), 0), round(float(zz[msk].max()), 0),
                   round(float(lat_c[ib1]), 3), round(float(lat_c[ib0]), 3), round(float(lon_c[jb0]), 3), round(float(lon_c[jb1]), 3), round(inb, 3), round(float(inn.mean()), 3), edge])
with open(os.path.join(OUT, 'catchment_summary_primary.csv'), 'x', newline='', encoding='utf-8-sig') as f:
    w = csv.writer(f); w.writerow(['station', 'label', 'dhm_area_km2', 'dem_area_km2', 'dem_over_dhm', 'cells', 'mean_elev_m', 'max_elev_m', 'south_lat', 'north_lat', 'west_lon', 'east_lon', 'share_inside_basin_polygon',
                                   'share_inside_Nepal_polygon_NAGARKOT_unshifted', 'touches_window_edge']); w.writerows(rows_c)

# candidate table: every radius
rows_k = []
for sid in sids:
    s = S[sid]; i0, j0 = s['raw']
    for R, (i, j, d) in s['cand'].items():
        pc = (i + 1) * Wp + j + 1; b = bits[pc]
        rows_k.append([sid, R, round(float(lon_c[j]), 5), round(float(lat_c[i]), 5), round(d * 1000), round(float(accn[i, j]), 1), round(float(accn[i, j]) / s['dhm'], 3), round(float(zz[i, j]), 0), s['elev'], b])
    rows_k.append([sid, 'raw_cell', round(float(lon_c[j0]), 5), round(float(lat_c[i0]), 5), 0, round(float(accn[i0, j0]), 1), round(float(accn[i0, j0]) / s['dhm'], 3), round(float(zz[i0, j0]), 0), s['elev'], bits[(i0 + 1) * Wp + j0 + 1]])
with open(os.path.join(OUT, 'station_candidate_outlets.csv'), 'x', newline='', encoding='utf-8-sig') as f:
    w = csv.writer(f); w.writerow(['station', 'search_radius_km', 'cell_lon', 'cell_lat', 'offset_from_recorded_coordinate_m', 'accumulation_km2', 'accumulation_over_dhm_area', 'dem_cell_elev_m', 'official_elev_m', 'downstream_station_bitmask']); w.writerows(rows_k)


# paths, merges
def path_from(cell):
    p = [cell]
    while True:
        t = tgt_arr[p[-1]]
        if t < 0 or t == p[-1]: break
        p.append(t)
        if len(p) > 3000000: break
    return p


paths = {sid: path_from(pcell[sid]) for sid in sids}
rows_p = []; lens = {}
for sid in sids:
    p = paths[sid]; pi = [(c // Wp - 1, c % Wp - 1) for c in p]
    d = 0.0
    for q in range(1, len(pi)):
        a, b = pi[q - 1], pi[q]; d += math.hypot((b[1] - a[1]) * dx_km[a[0]], (b[0] - a[0]) * dy_km)
    reach = [x for x in sids if x != sid and (bits[p[0]] >> sids.index(x)) & 1]
    lens[sid] = d
    rows_p.append([sid, round(d, 1), len(p), ';'.join(reach)])
with open(os.path.join(OUT, 'downstream_paths_summary.csv'), 'x', newline='', encoding='utf-8-sig') as f:
    w = csv.writer(f); w.writerow(['station', 'path_length_km_to_window_edge', 'cells', 'gauged_stations_downstream_on_path']); w.writerows(rows_p)
with open(os.path.join(OUT, 'downstream_paths_points.csv'), 'x', newline='', encoding='utf-8-sig') as f:
    w = csv.writer(f); w.writerow(['station', 'index_along_path', 'lon', 'lat', 'accumulation_km2'])
    for sid in sids:
        p = paths[sid]
        for q in range(0, len(p), max(1, int(2.0 / dy_km))):
            i, j = p[q] // Wp - 1, p[q] % Wp - 1; w.writerow([sid, q, round(float(lon_c[j]), 5), round(float(lat_c[i]), 5), round(float(accn[i, j]), 1)])
rows_m = []
for a in range(len(sids)):
    for b in range(a + 1, len(sids)):
        sa, sb_ = sids[a], sids[b]; pa = paths[sa]; setb = {c: q for q, c in enumerate(paths[sb_])}; hit = None
        for q, c in enumerate(pa):
            if c in setb: hit = (q, setb[c], c); break
        if hit is None: rows_m.append([sa, sb_, '', '', '', '', '']); continue
        c = hit[2]; i, j = c // Wp - 1, c % Wp - 1
        rows_m.append([sa, sb_, round(float(lon_c[j]), 5), round(float(lat_c[i]), 5), round(float(accn[i, j]), 1), round(hit[0] * dy_km, 1), round(hit[1] * dy_km, 1)])
with open(os.path.join(OUT, 'pairwise_first_common_downstream_cell.csv'), 'x', newline='', encoding='utf-8-sig') as f:
    w = csv.writer(f); w.writerow(['station_A', 'station_B', 'merge_lon', 'merge_lat', 'accumulation_km2_at_merge', 'approx_path_km_A_to_merge (cell count x cell size)', 'approx_path_km_B_to_merge']); w.writerows(rows_m)

# raw-cell channel check: distance from the raw coordinate to the nearest cell with accumulation >= 10 km2 (within 5 km)
rows_r = []
for sid in sids:
    i0, j0 = S[sid]['raw']; rad = int(5.0 / dy_km) + 1
    ia, ib = max(0, i0 - rad), min(H, i0 + rad + 1); ja, jb = max(0, j0 - rad), min(W, j0 + rad + 1)
    sub = accn[ia:ib, ja:jb] >= 10.0; ci, cj = np.nonzero(sub)
    if len(ci):
        dd = np.sqrt(((ci + ia - i0) * dy_km) ** 2 + ((cj + ja - j0) * dx_km[i0]) ** 2); k = int(np.argmin(dd)); rows_r.append([sid, round(float(dd[k]) * 1000), round(float(accn[ci[k] + ia, cj[k] + ja]), 1)])
    else: rows_r.append([sid, '', ''])
with open(os.path.join(OUT, 'raw_cell_to_nearest_channel_ge10km2.csv'), 'x', newline='', encoding='utf-8-sig') as f:
    w = csv.writer(f); w.writerow(['station', 'distance_m_raw_cell_to_nearest_cell_with_accum_ge_10km2', 'accumulation_km2_of_that_cell']); w.writerows(rows_r)

# ---- six-station nesting matrix (from bit labels) ----
rows_n = []
for a, sa in enumerate(sids):
    ma = (bitgrid & (1 << a)) > 0; aa = float(area_row[np.nonzero(ma)[0]].sum())
    for b, sb_ in enumerate(sids):
        if a == b: continue
        mb = (bitgrid & (1 << b)) > 0; inter = ma & mb; ia_ = float(area_row[np.nonzero(inter)[0]].sum())
        outlet_in = bool((bits[pcell[sa]] >> b) & 1)
        rows_n.append([sa, sb_, outlet_in, round(ia_, 1), round(ia_ / aa, 4)])
with open(os.path.join(OUT, 'six_station_nesting_matrix.csv'), 'x', newline='', encoding='utf-8-sig') as f:
    w = csv.writer(f); w.writerow(['station_A', 'station_B', 'A_is_upstream_of_B (A outlet drains through B outlet cell)', 'overlap_area_km2_of_A_and_B_catchments', 'overlap_as_fraction_of_A_area']); w.writerows(rows_n)

# ---- passive test stations from the DHM published list (positions and areas only; no discharge data) ----
tests = []
for r in csv.DictReader(open(REFCSV, encoding='utf-8-sig')):
    if r['station_number'] in sids: continue
    A = float(r['drainage_km2']); lat = float(r['lat_deg']); lon = float(r['lon_deg'])
    if A < 150 or not (82.9 < lon < 85.85 and 27.4 < lat < 29.3): continue
    tests.append((r['station_number'], r['river'] + ' at ' + r['location'], lat, lon, A, float(r['elevation_m']), r['lat_s'], r['lon_s'], r['lat_m'], r['lon_m']))
rows_t = []; tpaths = {}
for tid, lab, lat, lon, A, el, ls, los, lm, lom in tests:
    i0, j0 = cell_of(lon, lat); rad = int(1.05 / dy_km) + 1
    ia, ib = max(0, i0 - rad), min(H, i0 + rad + 1); ja, jb = max(0, j0 - rad), min(W, j0 + rad + 1)
    sub = accn[ia:ib, ja:jb]; ci = np.arange(ia, ib)[:, None]; cj = np.arange(ja, jb)[None, :]
    dk = np.sqrt(((oyw - (ci + .5) * cs - lat) * 110.574) ** 2 + ((oxw + (cj + .5) * cs - lon) * 111.320 * math.cos(math.radians(lat))) ** 2)
    s2 = np.where(dk <= max(1.0, dy_km * .75), sub, -1); k = np.unravel_index(np.argmax(s2), s2.shape); i, j = ia + k[0], ja + k[1]
    a_dem = float(accn[i, j]); pc = (i + 1) * Wp + j + 1; tpaths[tid] = path_from(pc)
    prec = 'seconds_given' if (int(ls) != 0 and int(los) != 0) else 'whole_minute_in_at_least_one_coordinate'
    rows_t.append([tid, lab, A, round(a_dem, 1), round(a_dem / A, 3), round(float(dk[k]) * 1000), el, round(float(zz[i, j]), 0), prec, 'flag_snapped_to_much_larger_river' if a_dem > 3 * A else ''])
with open(os.path.join(OUT, 'test_stations_area_check.csv'), 'x', newline='', encoding='utf-8-sig') as f:
    w = csv.writer(f); w.writerow(['station_number', 'river_and_location_DHM_list', 'dhm_listed_drainage_km2', 'dem_accumulation_km2_at_max_acc_cell_within_1km', 'dem_over_dhm', 'offset_m', 'official_elev_m', 'dem_cell_elev_m', 'coordinate_precision', 'flag']); w.writerows(rows_t)
allp = dict(paths); allp.update(tpaths)
labels_all = {s: S[s]['label'] for s in sids}; labels_all.update({t[0]: t[1] for t in tests})
rows_u = []
psets = {k: set(v) for k, v in allp.items()}
for a in allp:
    for b in allp:
        if a != b and allp[b][0] in psets[a]: rows_u.append([a, labels_all[a], b, labels_all[b]])   # B's outlet cell lies on A's downstream path => A is upstream of B
with open(os.path.join(OUT, 'upstream_downstream_pairs_all_stations.csv'), 'x', newline='', encoding='utf-8-sig') as f:
    w = csv.writer(f); w.writerow(['station_A (upstream)', 'A_label', 'station_B (downstream; A outlet cell drains through B outlet path)', 'B_label']); w.writerows(rows_u)

_t = np.array(tgt_arr, dtype=np.int64).reshape(Hp, Wp)[1:-1, 1:-1]
tgt_un = np.where(_t >= 0, (_t // Wp - 1) * W + (_t % Wp - 1), -1).astype(np.int32)       # flow target as flat index into the unpadded (H, W) grid; -1 = leaves the window
np.savez_compressed(os.path.join(OUT, 'grid_products.npz'), flow_target_flat=tgt_un, filled_elev_m=filled[1:-1, 1:-1].astype(np.float32), bitlabels=bitgrid, acc_km2=accn.astype(np.float32), elev_m=zz, lon_c=lon_c, lat_c=lat_c, primary_cells=np.array([primary[s] for s in sids]), station_ids=np.array(sids),
                    raw_cells=np.array([S[s]['raw'] for s in sids]), cell_deg=cs)
meta = dict(factor=FACT, cell_deg=cs, cell_m=round(dy_km * 1000, 1), grid=[H, W], window_lon=[LON0, LON1], window_lat=[LAT0, LAT1], nodata_cells_in_window=n_nodata, cells_raised_by_filling=n_raised,
            cells_using_parent_pointer=int((~has).sum()), fill_diagnostics=raise_diag, primary_radius_km=PRIMARY_R, radii_km=RADII, runtime_s=round(time.time() - T0), dem_native_pixel_deg=px, window_origin_lon_lat=[oxw, oyw])
with open(os.path.join(OUT, 'run_metadata.json'), 'x') as f: json.dump(meta, f, indent=1)
log('finished', meta)
