# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""Generate KMZ and CSV of the 64 primary and 12 near-boundary DHM rain gauges.
Coordinates as used in the analysis (official DHM list; workbook coordinates for 806/833 for 806/833). Usage: python -I r43_station_kmz.py <new_output_folder>"""
import os
GANDAKI_ROOT = os.environ.get('GANDAKI_ROOT', os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data')))
import sys, os, zipfile
from xml.sax.saxutils import escape
import numpy as np, pandas as pd
P = GANDAKI_ROOT; OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False)
s = pd.read_csv(os.path.join(P, '04_Processed_Data', 'station_selection', 'station_selection_all271.csv'), dtype={'index_number': str})
s = s[s.selected_primary | s.selected_sensitivity_near_boundary].copy(); a2 = s.index_number.isin(['806', '833'])
s['plat'] = np.where(a2, s.lat, s.list_lat); s['plon'] = np.where(a2, s.lon, s.list_lon); s['elev'] = np.where(a2, s.master_elev_m, s.list_elev_m)
s['lee'] = s.list_district.isin(['Mustang', 'Manang']) | a2
s['grp'] = np.where(~s.selected_primary, 'Near-boundary gauge (sensitivity set)', np.where(s.lee, 'Trans-Himalayan gauge (primary)', 'Windward gauge (primary)'))
assert s.selected_primary.sum() == 64 and len(s) == 76
STY = {'Windward gauge (primary)': 'ffb27200', 'Trans-Himalayan gauge (primary)': 'ff009fe6', 'Near-boundary gauge (sensitivity set)': 'ff808080'}  # KML colours aabbggrr
k = ['<?xml version="1.0" encoding="UTF-8"?>', '<kml xmlns="http://www.opengis.net/kml/2.2"><Document>',
     '<name>DHM rain gauges used in the CHIRPS v3.0 evaluation, Gandaki River Basin, Nepal (2011-2022)</name>',
     '<description>64 primary in-basin gauges and 12 near-boundary gauges (sensitivity set). Coordinates (WGS84) as used in the analysis.</description>']
for i, (g, col) in enumerate(STY.items()):
    k.append(f'<Style id="s{i}"><IconStyle><color>{col}</color><scale>0.9</scale><Icon><href>http://maps.google.com/mapfiles/kml/shapes/placemark_circle.png</href></Icon></IconStyle></Style>')
for i, g in enumerate(STY):
    k.append(f'<Folder><name>{escape(g)}</name>')
    for _, r in s[s.grp == g].sort_values('index_number').iterrows():
        el = '' if pd.isna(r.elev) else f'{float(r.elev):.0f} m'
        k.append(f'<Placemark><name>{escape(str(r["name"]))} ({r.index_number})</name><styleUrl>#s{i}</styleUrl>'
                 f'<description>DHM index {r.index_number}; district {escape(str(r.list_district))}; elevation {el}</description>'
                 f'<Point><coordinates>{r.plon:.4f},{r.plat:.4f},0</coordinates></Point></Placemark>')
    k.append('</Folder>')
k.append('</Document></kml>')
with zipfile.ZipFile(os.path.join(OUT, 'Gandaki_DHM_rain_gauges.kmz'), 'x', zipfile.ZIP_DEFLATED) as z: z.writestr('doc.kml', '\n'.join(k))
s[['index_number', 'name', 'list_district', 'plat', 'plon', 'elev', 'grp']].rename(columns={'plat': 'lat', 'plon': 'lon', 'elev': 'elev_m', 'list_district': 'district', 'grp': 'group'}).to_csv(os.path.join(OUT, 'gauge_locations.csv'), index=False, mode='x', encoding='utf-8-sig')
print(s.grp.value_counts().to_dict())
