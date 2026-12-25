# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""Read the DHM 1980-2022 daily rainfall workbook (stdlib zip/XML; workbook not modified) into a tidy long table.
QC rule: blank = missing; negative values -> missing (logged). Usage: python -I r27_extract_dhm_1980_2022.py <new_output_folder>"""
import os
GANDAKI_ROOT = os.environ.get('GANDAKI_ROOT', os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data')))
import sys, os, zipfile, re, hashlib, json
sys.dont_write_bytecode = True
import xml.etree.ElementTree as ET
import numpy as np, pandas as pd
SRC = os.path.join(GANDAKI_ROOT, '01_Raw_Data', '01_DHM_Station_Data', 'DHM_PCP_1980_2022_Removed_610 (1).xlsx')
EXPECT = 'E87F5400877A4DA2CB06F0F09B7B6BEF1EF966BA3EDD0C6589DD6F1A5AE16063'
OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False)
h = hashlib.sha256(open(SRC, 'rb').read()).hexdigest().upper(); assert h == EXPECT, h
M = '{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
z = zipfile.ZipFile(SRC)
ss = [''.join(t.text or '' for t in si.iter(M + 't')) for si in ET.fromstring(z.read('xl/sharedStrings.xml')).findall(M + 'si')]
names = [n for n in z.namelist() if re.fullmatch(r'xl/worksheets/sheet\d+\.xml', n)]; assert len(names) == 1, names


def col(ref):
    n = 0
    for ch in re.match(r'[A-Z]+', ref).group(): n = n * 26 + ord(ch) - 64
    return n - 1


rows = []
for row in ET.fromstring(z.read(names[0])).iter(M + 'row'):
    d = {}
    for c in row.findall(M + 'c'):
        v = c.find(M + 'v')
        if v is None: continue
        d[col(c.get('r'))] = ss[int(v.text)] if c.get('t') == 's' else v.text
    rows.append(d)
ncol = max(max(r) for r in rows if r) + 1
idx = [rows[0].get(j, '').strip() for j in range(1, ncol)]; nm = [rows[1].get(j, '').strip() for j in range(1, ncol)]
assert len(set(idx)) == len(idx) and all(re.fullmatch(r'\d+', i) for i in idx)
dates = pd.to_datetime('1899-12-30') + pd.to_timedelta([float(r[0]) for r in rows[2:]], 'D')
assert dates.is_monotonic_increasing and not dates.duplicated().any() and (pd.Series(dates).diff().dropna() == pd.Timedelta('1D')).all()
V = np.full((len(dates), len(idx)), np.nan)
for i, r in enumerate(rows[2:]):
    for j in range(1, ncol):
        if j in r: V[i, j - 1] = float(r[j])
neg = np.argwhere(V < 0); negrows = [dict(index_number=idx[j], name=nm[j], date=str(dates[i].date()), value=V[i, j]) for i, j in neg]; V[V < 0] = np.nan
st = pd.DataFrame(dict(index_number=idx, name=nm, n_valid=np.isfinite(V).sum(0)))
for a, b in ((1981, 2010), (2011, 2022)):
    m = (dates.year >= a) & (dates.year <= b); st[f'pct_valid_{a}_{b}'] = np.round(100 * np.isfinite(V[m]).mean(0), 1)
    yrs = pd.DataFrame(np.isfinite(V[m]), index=dates[m]).groupby(dates[m].year).mean(); st[f'complete_years_{a}_{b}'] = (yrs >= 0.9).sum(0).values
st.to_csv(os.path.join(OUT, 'dhm_1980_2022_station_inventory.csv'), index=False, mode='x', encoding='utf-8-sig')
L = pd.DataFrame(V, index=dates, columns=idx).stack().rename('value_mm').reset_index(); L.columns = ['date', 'index_number', 'value_mm']
L.to_csv(os.path.join(OUT, 'dhm_1980_2022_daily_long.csv'), index=False, mode='x', float_format='%.1f')
pd.DataFrame(negrows).to_csv(os.path.join(OUT, 'negative_values_set_missing.csv'), index=False, mode='x')
json.dump(dict(source=SRC, sha256=h, n_stations=len(idx), first=str(dates[0].date()), last=str(dates[-1].date()), n_values=len(L), n_negative=len(negrows)), open(os.path.join(OUT, 'run_record.json'), 'x'), indent=1)
print(len(idx), dates[0].date(), dates[-1].date(), len(L), negrows)
