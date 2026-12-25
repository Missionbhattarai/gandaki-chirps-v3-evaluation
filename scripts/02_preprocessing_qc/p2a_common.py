# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""Shared helpers for station-master preprocessing (read-only on inputs; exclusive-create for outputs).
Uses the Python standard library plus numpy, pandas, and matplotlib.path."""
import os
GANDAKI_ROOT = os.environ.get('GANDAKI_ROOT', os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data')))
import csv, math, os, re, struct, zipfile, datetime
import xml.etree.ElementTree as ET
import numpy as np

ROOT = GANDAKI_ROOT
RAW = os.path.join(ROOT, '01_Raw_Data')
DHM = os.path.join(RAW, '01_DHM_Station_Data')
BASIN_SHP = os.path.join(RAW, '05_Other_Data', 'gandaki_basin.shp')
OUT = os.path.join(ROOT, '04_Processed_Data', 'phase2a')
LOGS = os.path.join(OUT, 'logs')

WORKBOOKS = {
    'rainfall': dict(file='DHM_rainfall.xlsx', var='precip_24h', unit_label='mm'),
    'tmax': dict(file='DHM_tmax.xlsx', var='tmax', unit_label='degC'),
    'tmin': dict(file='DHM_tmin.xlsx', var='tmin', unit_label='degC'),
}

M = '{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
R = '{http://schemas.openxmlformats.org/officeDocument/2006/relationships}'


def col_letter(n):
    s = ''
    while n:
        n, r = divmod(n - 1, 26)
        s = chr(65 + r) + s
    return s


def _colnum(ref):
    n = 0
    for ch in re.match(r'[A-Z]+', ref).group(0):
        n = n * 26 + ord(ch) - 64
    return n


def read_sheet(path, sheet_index):
    """Returns dict(name, rows=[(excel_row, {col: (cell_type, raw_text, value)})]). Opens the file read-only."""
    z = zipfile.ZipFile(path, 'r')
    names = z.namelist()
    shared = []
    if 'xl/sharedStrings.xml' in names:
        for si in ET.parse(z.open('xl/sharedStrings.xml')).getroot().iter(M + 'si'):
            shared.append(''.join(t.text or '' for t in si.iter(M + 't')))
    wb = ET.parse(z.open('xl/workbook.xml')).getroot()
    rels = {r.get('Id'): r.get('Target') for r in ET.parse(z.open('xl/_rels/workbook.xml.rels')).getroot()}
    sh = list(wb.find(M + 'sheets'))[sheet_index]
    target = rels[sh.get(R + 'id')].lstrip('/')
    target = target if target.startswith('xl/') else 'xl/' + target
    rows = []
    for ev, el in ET.iterparse(z.open(target), events=('end',)):
        if el.tag == M + 'row':
            cells = {}
            for c in el.findall(M + 'c'):
                t = c.get('t'); v = c.find(M + 'v')
                if t == 'inlineStr':
                    raw = ''.join(x.text or '' for x in c.iter(M + 't')); val = raw
                elif v is None:
                    raw = None; val = None
                elif t == 's':
                    raw = shared[int(v.text)]; val = raw
                elif t in ('str', 'e', 'b'):
                    raw = v.text; val = raw
                else:
                    raw = v.text
                    try:
                        val = float(raw)
                    except Exception:
                        val = raw
                cells[_colnum(c.get('r'))] = (t or 'n', raw, val)
            rows.append((int(el.get('r')), cells))
            el.clear()
    z.close()
    return dict(name=sh.get('name'), rows=rows)


def create_new(path):
    """Exclusive create: raises FileExistsError rather than overwriting."""
    return open(path, 'x', newline='', encoding='utf-8-sig')


def write_csv(path, header, rows):
    with create_new(path) as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)
    return len(rows)


def read_csv_dicts(path):
    with open(path, newline='', encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))


def haversine_m(lat1, lon1, lat2, lon2):
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dphi = p2 - p1; dl = math.radians(lon2 - lon1)
    a = math.sin(dphi / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * 6371008.8 * math.asin(math.sqrt(a))


def read_basin_polygon():
    d = open(BASIN_SHP, 'rb').read()
    clen, = struct.unpack('>i', d[104:108])
    rec = d[108:108 + clen * 2]
    nparts, npts = struct.unpack('<ii', rec[36:44])
    pts = np.array(struct.unpack('<%dd' % (2 * npts), rec[44 + 4 * nparts:44 + 4 * nparts + 16 * npts])).reshape(-1, 2)
    return pts, nparts


def dist_to_boundary_km(lon, lat, pts):
    ky = 111.195; kx = 111.195 * math.cos(math.radians(lat))
    x = (pts[:, 0] - lon) * kx; y = (pts[:, 1] - lat) * ky
    x1, y1, x2, y2 = x[:-1], y[:-1], x[1:], y[1:]
    dx, dy = x2 - x1, y2 - y1
    L2 = dx * dx + dy * dy
    t = np.where(L2 > 0, -(x1 * dx + y1 * dy) / np.where(L2 > 0, L2, 1), 0)
    t = np.clip(t, 0, 1)
    px, py = x1 + t * dx, y1 + t * dy
    return float(np.sqrt(px * px + py * py).min())


def parse_stamp(s):
    """Parse 'MM/DD/YYYY HH:MM:SS' exactly as written; no time-zone shift, no day shift."""
    return datetime.datetime.strptime(s, '%m/%d/%Y %H:%M:%S')
