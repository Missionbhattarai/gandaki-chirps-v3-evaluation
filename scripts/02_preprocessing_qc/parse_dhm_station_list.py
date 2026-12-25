# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""Parse the DHM 'Published Station List 2019' (PDF text extracted with PyMuPDF; the PDF is not stored in the repository)
into a table, keeping rows inside the Gandaki study window. Read-only; new file only.
Usage: python -I parse_dhm_station_list.py <pdf_path> <output_csv>"""
import sys, re, csv, os
sys.dont_write_bytecode = True
import pymupdf
d = pymupdf.open(sys.argv[1])
tok = []
for p in d: tok += [t.strip() for t in p.get_text('text').splitlines() if t.strip()]
isint = lambda s: re.fullmatch(r'\d+', s) is not None
isnum = lambda s: re.fullmatch(r'\d+(\.\d+)?', s) is not None
rows = []; k = 0; bad = []
isdms = lambda s: re.fullmatch(r'\d+\s+\d+\s+\d+', s) is not None
while k < len(tok) - 8:
    if isint(tok[k]) and isnum(tok[k + 1]) and k + 2 < len(tok) and not isint(tok[k + 2]):
        # seq, station number, river, name (text tokens), lat 'd m s', lon 'd m s', elevation, area, from, to
        j = k + 2; txt = []
        while j < len(tok) and not isdms(tok[j]) and len(txt) < 4: txt.append(tok[j]); j += 1
        if j + 5 < len(tok) and isdms(tok[j]) and isdms(tok[j + 1]) and isint(tok[j + 2]) and isnum(tok[j + 3]) and isint(tok[j + 4]) and isint(tok[j + 5]) and int(tok[k]) <= 300 \
                and 1900 <= int(tok[j + 4]) <= 2030 and 1900 <= int(tok[j + 5]) <= 2030:
            la = [int(x) for x in tok[j].split()]; lo = [int(x) for x in tok[j + 1].split()]
            if 20 <= la[0] <= 32 and 78 <= lo[0] <= 90 and la[1] < 60 and la[2] < 60 and lo[1] < 60 and lo[2] < 60:
                rows.append([int(tok[k]), tok[k + 1], txt[0] if txt else '', ' '.join(txt[1:]), la[0], la[1], la[2], lo[0], lo[1], lo[2], int(tok[j + 2]), float(tok[j + 3]), int(tok[j + 4]), int(tok[j + 5])])
                k = j + 6; continue
        bad.append((k, tok[k:k + 12]))
    k += 1
out = []
for r in rows:
    lat = r[4] + r[5] / 60 + r[6] / 3600; lon = r[7] + r[8] / 60 + r[9] / 3600
    if 27.0 <= lat <= 29.8 and 82.5 <= lon <= 86.2: out.append(r + [round(lat, 5), round(lon, 5)])
with open(sys.argv[2], 'x', newline='', encoding='utf-8-sig') as f:
    w = csv.writer(f); w.writerow(['seq_no', 'station_number', 'river', 'location', 'lat_d', 'lat_m', 'lat_s', 'lon_d', 'lon_m', 'lon_s', 'elevation_m', 'drainage_km2', 'published_from', 'published_to', 'lat_deg', 'lon_deg']); w.writerows(out)
print('rows parsed', len(rows), 'in window', len(out), 'unparsed candidate starts', len(bad))
for b in bad[:8]: print('unparsed', b)
for r in out: print(r)
