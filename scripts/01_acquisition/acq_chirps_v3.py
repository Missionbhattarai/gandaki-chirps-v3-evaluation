# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""CHIRPS v3.0 daily (final) basin-window acquisition by HTTP range requests. Public data, no credentials.
Only the basin box is read from each global GeoTIFF (7200 x 2400, float32, LZW, one row per strip); the global files are NOT downloaded
(except one file in selftest mode, for validation). Outputs are new files only (exclusive-create). A year is written only when complete,
so an interrupted run is simply repeated; finished years are skipped (no duplicates).
Usage:  python -I acq_chirps_v3.py selftest <tmp_dir>
        python -I acq_chirps_v3.py run <prod: rnl|sat> <first_year> <last_year>"""
import os
GANDAKI_ROOT = os.environ.get('GANDAKI_ROOT', os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data')))
import sys, os, io, struct, hashlib, json, time, datetime, csv
sys.dont_write_bytecode = True
import urllib.request, urllib.error
import numpy as np
from PIL import Image
from concurrent.futures import ThreadPoolExecutor

ROOT = GANDAKI_ROOT
DEST = os.path.join(ROOT, '01_Raw_Data', '06_Public_Acquired', 'CHIRPS_v3_daily')
BASE = 'https://data.chc.ucsb.edu/products/CHIRPS/v3.0/daily/final/{prod}/{y}/chirps-v3.0.{prod}.{y}.{m:02d}.{d:02d}.tif'
UA = 'gandaki-chirps-v3-evaluation/1.0 (academic research)'
# basin bounding box: 82.75-85.95 E, 27.20-29.45 N on the 0.05-degree grid (top-left origin -180, 60)
R0, R1, C0, C1 = 611, 656, 5255, 5319        # rows [611,656) = 45, cols [5255,5319) = 64
NR, NC = R1 - R0, C1 - C0
LAT = 60 - (np.arange(R0, R1) + 0.5) * 0.05
LON = -180 + (np.arange(C0, C1) + 0.5) * 0.05
THREADS = 5      # 12 threads triggered HTTP 429 from the server; reduced


import threading
_lock = threading.Lock()
EVENTS = os.path.join(DEST, 'rnl', 'logs', 'acquisition_events.csv')      # append-only event log written by this script (UTC timestamps)


def ev(kind, year, detail=''):
    os.makedirs(os.path.dirname(EVENTS), exist_ok=True)
    with _lock, open(EVENTS, 'a', newline='', encoding='utf-8') as f:
        csv.writer(f).writerow([datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds'), kind, year, detail])


def http(url, rng=None, method='GET', tries=10):
    h = {'User-Agent': UA}
    if rng: h['Range'] = 'bytes=' + rng
    for k in range(tries):
        try:
            r = urllib.request.urlopen(urllib.request.Request(url, headers=h, method=method), timeout=90)
            return r.status, dict(r.headers), r.read()
        except urllib.error.HTTPError as e:
            if e.code in (404, 403, 416):
                raise
            err = e
            if e.code in (429, 503):                       # the server asks for less traffic: wait as long as Retry-After says, else back off
                ra = e.headers.get('Retry-After', '')
                wait = max(1, min(900, int(ra))) if ra.isdigit() else min(300, 20 * (k + 1))
                ev('HTTP_%d' % e.code, url.split('/')[-2], 'Retry-After=%s; waiting %d s; %s' % (ra or 'absent', wait, url.split('/')[-1]))
                time.sleep(wait)
        except Exception as e:
            err = e
        time.sleep(min(60, 2 ** k))
    raise RuntimeError('failed after retries: %s %s' % (url, err))


def parse_ifd(buf, buf_start, ifd_off):
    i = ifd_off - buf_start
    n = struct.unpack('<H', buf[i:i + 2])[0]
    ent = {}
    for k in range(n):
        tag, typ, cnt, val = struct.unpack('<HHII', buf[i + 2 + 12 * k:i + 14 + 12 * k])
        ent[tag] = (typ, cnt, val)
    return ent


def read_array(url, buf, buf_start, ent, tag, fmt, size):
    typ, cnt, val = ent[tag]
    if cnt * size <= 4:
        raw = struct.pack('<I', val)[:cnt * size]
    elif buf_start <= val and val + cnt * size <= buf_start + len(buf):
        raw = buf[val - buf_start:val - buf_start + cnt * size]
    else:
        raw = http(url, '%d-%d' % (val, val + cnt * size - 1))[2]
    return struct.unpack('<%d%s' % (cnt, fmt), raw)


def window_from_url(url):
    """returns (array[NR, NC] float32, meta dict). Validates the file structure first."""
    st, hd, tail = http(url, '-24000')          # suffix range: the IFD and its arrays sit at the end of these files
    cr = hd.get('Content-Range') or hd.get('content-range')
    total = int(cr.split('/')[1])
    tstart = total - len(tail)
    meta = dict(content_length=total, last_modified=hd.get('Last-Modified', ''), etag=hd.get('ETag', ''))
    # locate the IFD from its first entry (tag 256 ImageWidth, SHORT, count 1, value 7200); the header request is only the fallback
    sig = struct.pack('<HHIHH', 256, 3, 1, 7200, 0)
    pos = tail.find(sig)
    if pos >= 2 and tail.count(sig) == 1:
        ifd_off = tstart + pos - 2
        b = None
    else:
        b = http(url, '0-7')[2]
        if b[:4] != b'II*\x00':
            raise RuntimeError('not a little-endian classic TIFF: ' + url)
        ifd_off = struct.unpack('<I', b[4:8])[0]
    if ifd_off < tstart:
        tail = http(url, '%d-%d' % (ifd_off, total - 1))[2]; tstart = ifd_off
    ent = parse_ifd(tail, tstart, ifd_off)
    g = lambda t: ent[t][2]
    ok = (g(256) == 7200 and g(257) == 2400 and g(258) == 32 and g(259) == 5 and g(278) == 1 and g(339) == 3 and g(277) == 1 and g(284) == 1 and 317 not in ent)
    if not ok:
        raise RuntimeError('unexpected TIFF structure: ' + url)
    scale = read_array(url, tail, tstart, ent, 33550, 'd', 8); tie = read_array(url, tail, tstart, ent, 33922, 'd', 8)
    if not (abs(scale[0] - 0.05) < 1e-9 and abs(scale[1] - 0.05) < 1e-9 and abs(tie[3] + 180) < 1e-9 and abs(tie[4] - 60) < 1e-9):
        raise RuntimeError('unexpected georeferencing: %s %s' % (scale, tie))
    offs = read_array(url, tail, tstart, ent, 273, 'I', 4); cnts = read_array(url, tail, tstart, ent, 279, 'I', 4)
    o = offs[R0:R1]; c = cnts[R0:R1]
    a, z = min(o), max(x + y for x, y in zip(o, c))
    data = http(url, '%d-%d' % (a, z - 1))[2]
    if len(data) != z - a:
        raise RuntimeError('short read: ' + url)
    # mini TIFF holding only the window rows (same compression); decoded by libtiff inside Pillow
    nent = 11; hdr = 8; ifd_len = 2 + nent * 12 + 4
    offs_pos = hdr + ifd_len; cnts_pos = offs_pos + 4 * NR; data_pos = cnts_pos + 4 * NR
    S = lambda v: struct.pack('<H', v) + b'\x00\x00'
    L = lambda v: struct.pack('<I', v)
    rows = [(256, 3, 1, S(7200)), (257, 3, 1, S(NR)), (258, 3, 1, S(32)), (259, 3, 1, S(5)), (262, 3, 1, S(1)),
            (273, 4, NR, L(offs_pos)), (277, 3, 1, S(1)), (278, 3, 1, S(1)), (279, 4, NR, L(cnts_pos)), (284, 3, 1, S(1)), (339, 3, 1, S(3))]
    t = bytearray(b'II*\x00' + L(hdr) + struct.pack('<H', nent))
    for tag, typ, cnt, v in rows:
        t += struct.pack('<HHI', tag, typ, cnt) + v
    t += L(0)
    t += struct.pack('<%dI' % NR, *[data_pos + (x - a) for x in o]) + struct.pack('<%dI' % NR, *c) + data
    img = Image.open(io.BytesIO(bytes(t)))
    arr = np.array(img, dtype=np.float32)
    if arr.shape != (NR, 7200):
        raise RuntimeError('decoded shape %s' % (arr.shape,))
    return arr[:, C0:C1].copy(), meta


def selftest(tmp_dir):
    url = BASE.format(prod='rnl', y=2020, m=1, d=1)
    full_path = os.path.join(tmp_dir, 'selftest_chirps-v3.0.rnl.2020.01.01.tif')
    st, hd, b = http(url)
    open(full_path, 'wb').write(b)
    h = hashlib.sha256(b).hexdigest().upper()
    full = np.array(Image.open(io.BytesIO(b)), dtype=np.float32)
    win, meta = window_from_url(url)
    ref = full[R0:R1, C0:C1]
    eq = bool(np.array_equal(win, ref))
    vals = win.ravel()
    out = dict(url=url, full_file_bytes=len(b), full_file_sha256=h, full_shape=list(full.shape), window_shape=list(win.shape), window_equals_full_decode=eq,
               window_min=float(vals.min()), window_max=float(vals.max()), n_negative=int((vals < 0).sum()), n_nan=int(np.isnan(vals).sum()),
               full_min=float(np.nanmin(full)), full_n_negative=int((full < 0).sum()), distinct_negative_values=sorted(set(np.unique(full[full < 0]).tolist()))[:5], meta=meta)
    print(json.dumps(out, indent=1))
    return out


def fetch_day(prod, d):
    url = BASE.format(prod=prod, y=d.year, m=d.month, d=d.day)
    arr, meta = window_from_url(url)
    return d, url, arr, meta


def run(prod, y0, y1):
    os.makedirs(os.path.join(DEST, prod, 'logs'), exist_ok=True)
    failed = []
    ev('RUN_START', '', f'{prod} {y0}-{y1}; threads {THREADS}')
    for y in range(y0, y1 + 1):
        final = os.path.join(DEST, prod, f'chirps_v3_{prod}_{y}_basinbox.npz')
        if os.path.exists(final):
            ev('YEAR_SKIPPED_ALREADY_PRESENT', y); print(y, 'already present, skipped', flush=True); continue
        t0 = time.time()
        days = [datetime.date(y, 1, 1) + datetime.timedelta(k) for k in range((datetime.date(y + 1, 1, 1) - datetime.date(y, 1, 1)).days)]
        res = None
        for attempt in range(1, 4):
            ev('YEAR_START', y, f'attempt {attempt}; threads {THREADS}')
            try:
                with ThreadPoolExecutor(THREADS) as ex:
                    res = list(ex.map(lambda d: fetch_day(prod, d), days))
                break
            except Exception as e:
                ev('YEAR_ATTEMPT_FAILED', y, f'attempt {attempt}: {str(e)[:300]}')
                if attempt < 3:
                    time.sleep(600)                          # cool down before retrying the whole year; nothing was written
        if res is None:
            ev('YEAR_FAILED', y, 'gave up after 3 attempts; no file written; rerun the script to retry this year')
            failed.append(y); continue
        data = np.stack([r[2] for r in res]).astype(np.float32)
        dates = np.array([r[0].isoformat() for r in res])
        meta = dict(product=f'CHIRPS v3.0 daily final {prod}', variable='precipitation', units='mm/day', grid_degrees=0.05, lat_order='north to south (cell centres)',
                    lon_order='west to east (cell centres)', box_W_E_S_N=[82.75, 85.95, 27.20, 29.45], row_col_window_global_grid=[R0, R1, C0, C1],
                    source_url_pattern=BASE, citation='Funk et al. (2026), Scientific Data 13, 718, doi:10.1038/s41597-026-07096-4; dataset doi:10.15780/G2JQ0P',
                    licence='CC BY 4.0 (CHC page)', acquired_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(), method='HTTP range request of the basin rows of each global GeoTIFF; values stored as read, no no-data masking, no unit change')
        tmp = final + '.partial'
        if os.path.exists(tmp):
            os.remove(tmp)                                   # stale temp file of an interrupted write by this script; never a finished file
        with open(tmp, 'xb') as f:
            np.savez_compressed(f, precip_mm_day=data, dates=dates, lat=LAT, lon=LON, meta=json.dumps(meta))
        os.rename(tmp, final)   # fails if the final name exists: never overwrites
        with open(os.path.join(DEST, prod, 'logs', f'{prod}_{y}_download_log.csv'), 'x', newline='', encoding='utf-8-sig') as f:
            w = csv.writer(f); w.writerow(['date', 'url', 'remote_file_bytes', 'last_modified', 'etag', 'window_sha256'])
            for d, url, arr, m in res:
                w.writerow([d.isoformat(), url, m['content_length'], m['last_modified'], m['etag'], hashlib.sha256(arr.tobytes()).hexdigest().upper()])
        ev('YEAR_DONE', y, '%d days in %.0f s' % (len(days), time.time() - t0))
        print(y, 'done', len(days), 'days, %.0f s' % (time.time() - t0), flush=True)
    ev('RUN_END', '', 'years failed: %s' % (failed or 'none'))
    if failed:
        sys.exit(1)


if __name__ == '__main__':
    if sys.argv[1] == 'selftest':
        selftest(sys.argv[2])
    else:
        run(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))
