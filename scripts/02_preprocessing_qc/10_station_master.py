# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""Build station master and workbook crosswalk. Reads inputs only; creates new CSVs."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p2a_common import *
from matplotlib.path import Path

NEAR_KM = 10.0      # assumption: OUTSIDE stations within this distance of the polygon edge -> NEAR_BOUNDARY
EDGE_NOTE_KM = 5.0  # inside stations within this distance get a note only (class stays IN_BASIN)

pts, nparts = read_basin_polygon()
poly = Path(pts)

# ---- read Stations sheets and data headers
cross = []   # one row per data column per workbook
for key, wb in WORKBOOKS.items():
    path = os.path.join(DHM, wb['file'])
    st = read_sheet(path, 1)
    data = read_sheet(path, 0)
    st_rows = [(rn, c) for rn, c in st['rows'][1:]]
    hdr = data['rows'][0][1]
    nrow = len(data['rows']) - 1
    # sanity: station sheet header
    sh_hdr = [st['rows'][0][1][i][1] for i in sorted(st['rows'][0][1])]
    by_name = {}
    for rn, c in st_rows:
        nm = c[2][1]
        by_name.setdefault(nm, []).append((rn, c))
    # per-column state
    for col in sorted(hdr):
        if col == 1:
            continue
        h = hdr[col][1]
        name_from_header = h.rsplit(' (', 1)[0]
        pos = col - 2  # expected position in station sheet
        st_match = by_name.get(name_from_header, [])
        pos_row = st_rows[pos] if pos < len(st_rows) else None
        pos_name = pos_row[1][2][1] if pos_row else None
        # column cell states
        n_num = n_empty_str = n_nocell = n_other = 0
        for rn, cells in data['rows'][1:]:
            cell = cells.get(col)
            if cell is None:
                n_nocell += 1
            elif isinstance(cell[2], float):
                n_num += 1
            elif cell[2] in (None, ''):
                n_empty_str += 1
            else:
                n_other += 1
        srow = st_match[0] if len(st_match) == 1 else None
        if srow is None:
            raise SystemExit(f'Header {h!r} in {wb["file"]} matched {len(st_match)} station rows')
        rn, c = srow
        g = lambda k: c[k][1] if k in c else None
        cross.append(dict(
            workbook=wb['file'], var_key=key, data_sheet=data['name'], station_sheet=st['name'],
            data_col_letter=col_letter(col), data_col_number=col, header_raw=h, name_from_header=name_from_header,
            station_sheet_row=rn, position_matches_header=(pos_name == name_from_header), station_sheet_name_at_position=pos_name,
            index_raw=g(1), name=g(2), district=g(3), lat=c[4][2], lon=c[5][2], elevation_m=c[6][2],
            n_data_rows=nrow, n_numeric=n_num, n_blank_empty_string=n_empty_str, n_blank_no_cell=n_nocell, n_other=n_other,
            column_state='ALL_BLANK' if n_num == 0 else 'HAS_DATA'))

# ---- station uids: unique by (name, index_raw)
def idx_num(s):
    m = re.search(r'\d+', s or '')
    return int(m.group(0)) if m else -1
uniq = {}
for r in cross:
    uniq.setdefault((r['name'], r['index_raw']), []).append(r)
order = sorted(uniq, key=lambda k: (idx_num(k[1]), k[0]))
uid_of = {k: f'DHM_S{i + 1:02d}' for i, k in enumerate(order)}
for r in cross:
    r['station_uid'] = uid_of[(r['name'], r['index_raw'])]

# ---- master
master = []
info = {}
for k in order:
    rows = uniq[k]
    uid = uid_of[k]
    lat0, lon0, el0 = rows[0]['lat'], rows[0]['lon'], rows[0]['elevation_m']
    coord_consistent = all(abs(r['lat'] - lat0) < 1e-9 and abs(r['lon'] - lon0) < 1e-9 and abs(r['elevation_m'] - el0) < 1e-9 for r in rows)
    inside = bool(poly.contains_point((lon0, lat0)))
    d = dist_to_boundary_km(lon0, lat0, pts)
    if inside:
        cls = 'IN_BASIN'; rule = 'inside polygon'
        if d <= EDGE_NOTE_KM:
            rule += f'; within {EDGE_NOTE_KM:g} km of polygon edge (class kept per D2: actual polygon location)'
    elif d <= NEAR_KM:
        cls = 'NEAR_BOUNDARY'; rule = f'outside polygon, within {NEAR_KM:g} km of edge'
    else:
        cls = 'OUTSIDE'; rule = f'outside polygon, more than {NEAR_KM:g} km from edge'
    st = {}
    for r in rows:
        st[r['var_key']] = r
    def hasdata(vk):
        return (st[vk]['column_state'] == 'HAS_DATA') if vk in st else None
    info[uid] = dict(name=k[0], index_raw=k[1], lat=lat0, lon=lon0, el=el0)
    master.append(dict(station_uid=uid, name=k[0], index_raw=k[1], index_numeric=idx_num(k[1]), district=rows[0]['district'],
                       lat=lat0, lon=lon0, elevation_m=el0,
                       in_rainfall_workbook='rainfall' in st, in_tmax_workbook='tmax' in st, in_tmin_workbook='tmin' in st,
                       rainfall_column_has_data=hasdata('rainfall'), tmax_column_has_data=hasdata('tmax'), tmin_column_has_data=hasdata('tmin'),
                       coords_consistent_across_workbooks=coord_consistent, inside_polygon=inside,
                       signed_distance_to_polygon_edge_km=round(d if inside else -d, 3),
                       basin_class=cls, basin_class_rule=rule))

# shared-index analysis (same numeric index, different station entries)
by_num = {}
for m in master:
    by_num.setdefault(m['index_numeric'], []).append(m)
for m in master:
    others = [o for o in by_num[m['index_numeric']] if o['station_uid'] != m['station_uid']]
    m['shares_index_number_with'] = ';'.join(f"{o['station_uid']}({o['name']}, idx '{o['index_raw']}')" for o in others)

# ---- empty-column identity verification (condition 3)
ident = []
for r in cross:
    if r['column_state'] != 'ALL_BLANK':
        continue
    me = info[r['station_uid']]
    peers = [m for m in master if m['index_numeric'] == idx_num(me['index_raw']) and m['station_uid'] != r['station_uid']]
    # nearest data-bearing station regardless of index
    best = None
    for m in master:
        if m['station_uid'] == r['station_uid']:
            continue
        if not any(m[k] for k in ('rainfall_column_has_data', 'tmax_column_has_data', 'tmin_column_has_data')):
            continue
        dd = haversine_m(me['lat'], me['lon'], m['lat'], m['lon'])
        if best is None or dd < best[0]:
            best = (dd, m)
    for p in peers:
        dd = haversine_m(me['lat'], me['lon'], p['lat'], p['lon'])
        same_name_part = (me['name'].lower() in p['name'].lower()) or (p['name'].lower() in me['name'].lower())
        if dd < 50 and abs(me['el'] - p['elevation_m']) < 5:
            verdict = 'POSSIBLY_SAME_SITE_NOT_CONFIRMED (coordinates within 50 m, elevation within 5 m; different name text)'
        else:
            verdict = 'NOT_ASSUMED_DUPLICATE (same index number but coordinates and/or elevation differ)'
        ident.append(dict(workbook=r['workbook'], empty_column_header=r['header_raw'], station_uid=r['station_uid'], name=me['name'], index_raw=me['index_raw'],
                          lat=me['lat'], lon=me['lon'], elevation_m=me['el'],
                          peer_uid=p['station_uid'], peer_name=p['name'], peer_index_raw=p['index_raw'], peer_lat=p['lat'], peer_lon=p['lon'], peer_elevation_m=p['elevation_m'],
                          distance_to_peer_m=round(dd, 1), elevation_diff_m=round(me['el'] - p['elevation_m'], 1),
                          peer_has_data_in_this_workbook=bool(any(x['station_uid'] == p['station_uid'] and x['workbook'] == r['workbook'] and x['column_state'] == 'HAS_DATA' for x in cross)),
                          verdict=verdict, treatment='kept in master and crosswalk; no observations to analyse; not merged with peer'))
    if not peers:
        ident.append(dict(workbook=r['workbook'], empty_column_header=r['header_raw'], station_uid=r['station_uid'], name=me['name'], index_raw=me['index_raw'],
                          lat=me['lat'], lon=me['lon'], elevation_m=me['el'], peer_uid='', peer_name='', peer_index_raw='', peer_lat='', peer_lon='', peer_elevation_m='',
                          distance_to_peer_m='', elevation_diff_m='', peer_has_data_in_this_workbook='',
                          verdict='NO_PEER_WITH_SAME_INDEX_NUMBER (column simply empty)',
                          treatment='kept in master and crosswalk; no observations to analyse'))
        if best:
            ident[-1]['peer_uid'] = '(nearest data station) ' + best[1]['station_uid']
            ident[-1]['peer_name'] = best[1]['name']; ident[-1]['distance_to_peer_m'] = round(best[0], 1)

# ---- write
mh = list(master[0].keys())
write_csv(os.path.join(OUT, 'station_master.csv'), mh, [[m[k] for k in mh] for m in master])
ch = ['station_uid', 'workbook', 'var_key', 'data_sheet', 'data_col_letter', 'data_col_number', 'header_raw', 'name_from_header', 'station_sheet', 'station_sheet_row',
      'position_matches_header', 'index_raw', 'name', 'district', 'lat', 'lon', 'elevation_m', 'n_data_rows', 'n_numeric', 'n_blank_empty_string', 'n_blank_no_cell', 'n_other', 'column_state']
cross.sort(key=lambda r: (r['station_uid'], r['workbook']))
write_csv(os.path.join(OUT, 'station_crosswalk.csv'), ch, [[r[k] for k in ch] for r in cross])
ih = list(ident[0].keys())
write_csv(os.path.join(OUT, 'empty_column_identity_check.csv'), ih, [[i[k] for k in ih] for i in ident])
print('stations', len(master), 'crosswalk rows', len(cross), 'empty-column checks', len(ident))
for m in master:
    print(m['station_uid'], m['index_raw'], m['name'][:28].ljust(28), m['basin_class'].ljust(13), m['signed_distance_to_polygon_edge_km'], m['coords_consistent_across_workbooks'],
          [m['rainfall_column_has_data'], m['tmax_column_has_data'], m['tmin_column_has_data']])
print('position mismatches:', [(r['workbook'], r['header_raw']) for r in cross if not r['position_matches_header']])
for i in ident:
    print(i['workbook'][-8:], i['name'], '|', i['peer_name'], i['distance_to_peer_m'], i['elevation_diff_m'], i['verdict'][:60])
