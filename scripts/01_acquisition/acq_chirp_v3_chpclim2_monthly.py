# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""Basin-window acquisition of CHIRP v3.0 monthly (2011-2022) and CHPclim v2 monthly normals (1991-2020) by HTTP range requests.
Public data, no credentials. Same basin window as acq_chirps_v3.py. New files only.
Usage: python -I acq_chirp_v3_chpclim2_monthly.py clim|chirp"""
import sys, os, io, struct, json, csv, hashlib, datetime
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from PIL import Image
from concurrent.futures import ThreadPoolExecutor
import acq_chirps_v3 as A

ROOT = os.path.join(A.GANDAKI_ROOT, '01_Raw_Data', '06_Public_Acquired')
P = 'https://data.chc.ucsb.edu/products/'
CLIM = P + 'CHPclim/v2/monthly_9090/CHPclim2.90-90.{m:02d}.tif'
CHIRP = P + 'CHIRP/v3.0/monthly/global/tifs/chirp-v3.0.{y}.{m:02d}.tif'
SZ = {3: ('H', 2), 4: ('I', 4), 12: ('d', 8)}


def window(url):
    st, hd, head = A.http(url, '0-7')
    total = int((hd.get('Content-Range') or hd.get('content-range')).split('/')[1])
    if head[:4] != b'II*\x00': raise RuntimeError('not a classic little-endian TIFF ' + url)
    off = struct.unpack('<I', head[4:8])[0]
    buf = A.http(url, '%d-%d' % (off, min(off + 3999, total - 1)))[2]
    e = A.parse_ifd(buf, off, off)
    rd = lambda t: A.read_array(url, buf, off, e, t, *SZ[e[t][0]])
    v = lambda t: e[t][2] & 0xFFFF if e[t][0] == 3 else e[t][2]
    if not (v(256) == 7200 and v(258) == 32 and v(278) == 1 and v(339) == 3 and v(277) == 1 and v(259) in (1, 5) and 317 not in e):
        raise RuntimeError('unexpected TIFF structure ' + url)
    sc, tie = rd(33550), rd(33922)
    if not (abs(sc[0] - .05) < 1e-9 and abs(sc[1] - .05) < 1e-9 and abs(tie[3] + 180) < 1e-9): raise RuntimeError('unexpected georeferencing ' + url)
    shift = (tie[4] - 60) / 0.05                              # rows between this file's top edge and 60 N
    if abs(shift - round(shift)) > 1e-6: raise RuntimeError('grid not aligned ' + url)
    r0, r1 = A.R0 + int(round(shift)), A.R1 + int(round(shift))
    o, c = rd(273)[r0:r1], rd(279)[r0:r1]
    lo, hi = min(o), max(a + b for a, b in zip(o, c))
    if hi - lo > 6_000_000: raise RuntimeError('rows not contiguous ' + url)
    data = A.http(url, '%d-%d' % (lo, hi - 1))[2]
    out = np.empty((A.NR, A.NC), np.float32)
    for k, (a, b) in enumerate(zip(o, c)):
        s = data[a - lo:a - lo + b]
        if v(259) == 1: row = np.frombuffer(s, '<f4')
        else:                                                 # LZW strip: wrap in a one-row TIFF for Pillow
            tags = [(256, 3, 1, 7200), (257, 3, 1, 1), (258, 3, 1, 32), (259, 3, 1, 5), (262, 3, 1, 1), (273, 4, 1, 8 + 2 + 12 * 10 + 4),
                    (277, 3, 1, 1), (278, 3, 1, 1), (279, 4, 1, len(s)), (339, 3, 1, 3)]
            t = b'II*\x00' + struct.pack('<I', 8) + struct.pack('<H', 10) + b''.join(struct.pack('<HHII', *x) for x in tags) + struct.pack('<I', 0) + s
            row = np.array(Image.open(io.BytesIO(t)), np.float32).ravel()
        if row.size != 7200: raise RuntimeError('row size %d' % row.size)
        out[k] = row[A.C0:A.C1]
    return out, total, hd.get('Last-Modified', '')


def main(kind):
    if kind == 'clim': keys = [(0, m) for m in range(1, 13)]; url = lambda k: CLIM.format(m=k[1]); d, n = 'CHPclim_v2_monthly', 'chpclim_v2_1991-2020_monthly_basinbox'
    else: keys = [(y, m) for y in range(2011, 2023) for m in range(1, 13)]; url = lambda k: CHIRP.format(y=k[0], m=k[1]); d, n = 'CHIRP_v3_monthly', 'chirp_v3_monthly_2011-2022_basinbox'
    D = os.path.join(ROOT, d); os.makedirs(D, exist_ok=True); f = os.path.join(D, n + '.npz')
    if os.path.exists(f): print('already present', f); return
    with ThreadPoolExecutor(4) as ex: R = list(ex.map(lambda k: window(url(k)), keys))
    arr = np.stack([r[0] for r in R]); meta = dict(source=url(keys[0]), units='mm/month', window=[A.R0, A.R1, A.C0, A.C1], acquired_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(), method='HTTP range request; values as read')
    with open(f, 'xb') as h: np.savez_compressed(h, precip_mm_month=arr, keys=np.array(keys), lat=A.LAT, lon=A.LON, meta=json.dumps(meta))
    with open(os.path.join(D, n + '_log.csv'), 'x', newline='', encoding='utf-8-sig') as h:
        w = csv.writer(h); w.writerow(['year', 'month', 'url', 'remote_bytes', 'last_modified', 'window_sha256'])
        for k, r in zip(keys, R): w.writerow([*k, url(k), r[1], r[2], hashlib.sha256(r[0].tobytes()).hexdigest().upper()])
    print(f, arr.shape, 'min/max', float(arr.min()), float(arr.max()))


main(sys.argv[1])
