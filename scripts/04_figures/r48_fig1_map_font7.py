# Copy of r47_study_area_map_no_inset.py with all text raised to >= 7 pt (2026-12-24).
"""R47: Figure 1 without the Nepal locator inset (JHRS: maps show the study area only; author decision 2026-12-23). Otherwise identical to r35."""
"""R35: copy of r24 with the 64 + 12 gauge expanded network (protocol 10). Original docstring: R24: study-area map (manuscript Fig. 1, CHIRPS-only paper). Inputs read-only: 270 m DEM window and D9 catchment bit labels (d9_topology_verification/run_270m_fifo/grid_products.npz),
basin polygon and Nepal boundary shapefiles, DHM station master (rain gauges), discharge station metadata. 600 dpi PNG + PDF (vector overlays). Usage: python -I r24_study_area_map.py <new_output_folder>"""
import sys, os, struct
sys.dont_write_bytecode = True
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib.patheffects
from matplotlib.path import Path
from matplotlib.colors import BoundaryNorm, ListedColormap
import os as _gr_os; GANDAKI_ROOT = _gr_os.environ.get('GANDAKI_ROOT', _gr_os.path.normpath(_gr_os.path.join(_gr_os.path.dirname(_gr_os.path.abspath(__file__)), '..', '..', 'data')))  # code-release edit: configurable project root
P = GANDAKI_ROOT; OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False)
plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'axes.linewidth': 0.6, 'savefig.dpi': 600, 'pdf.fonttype': 42})


def read_shp_parts(fn):
    d = open(fn, 'rb').read(); i = 100; parts_all = []
    while i < len(d):
        clen = struct.unpack('>i', d[i + 4:i + 8])[0]; rec = d[i + 8:i + 8 + clen * 2]; i += 8 + clen * 2
        if struct.unpack('<i', rec[:4])[0] not in (5, 15): continue
        npart, npt = struct.unpack('<ii', rec[36:44]); idx = list(struct.unpack('<%di' % npart, rec[44:44 + 4 * npart])) + [npt]
        pts = np.array(struct.unpack('<%dd' % (2 * npt), rec[44 + 4 * npart:44 + 4 * npart + 16 * npt])).reshape(-1, 2)
        parts_all += [pts[idx[k]:idx[k + 1]] for k in range(npart)]
    return parts_all


z = np.load(P + r'\04_Processed_Data\d9_topology_verification\run_270m_fifo\grid_products.npz'); E = z['elev_m'].astype(float); lon, lat = z['lon_c'], z['lat_c']; bit = z['bitlabels']; sids = list(z['station_ids'])
basin = read_shp_parts(P + r'\01_Raw_Data\05_Other_Data\gandaki_basin.shp'); nepal = read_shp_parts(P + r'\01_Raw_Data\05_Other_Data\Nepal_Boundary\Nepal.shp')
LO, LA = np.meshgrid(lon, lat); inside = Path(basin[0]).contains_points(np.c_[LO.ravel(), LA.ravel()]).reshape(E.shape)
# hillshade (azimuth 315, altitude 45)
dy = 0.0025 * 111320.0; dx = dy * np.cos(np.radians(lat))[:, None]; gy, gx = np.gradient(E); gx = gx / dx; gy = -gy / dy if lat[0] > lat[-1] else gy / dy
slope = np.arctan(np.hypot(gx, gy)); aspect = np.arctan2(-gx, gy); az, alt = np.radians(315), np.radians(45)
hs = np.clip(np.sin(alt) * np.cos(slope) + np.cos(alt) * np.sin(slope) * np.cos(az - aspect), 0, 1)
edges = [0, 500, 1000, 1500, 2000, 3000, 4000, 9000]; labels = ['B1 <500', 'B2 500–1000', 'B3 1000–1500', 'B4 1500–2000', 'B5 2000–3000', 'B6 3000–4000', 'B7 ≥4000']
cmap = ListedColormap(plt.get_cmap('viridis')(np.linspace(0.0, 1.0, 7))); norm = BoundaryNorm(edges, 7)
ext = [lon.min() - 0.00125, lon.max() + 0.00125, lat.min() - 0.00125, lat.max() + 0.00125]
fig = plt.figure(figsize=(7.09, 4.9)); ax = fig.add_axes([0.06, 0.08, 0.68, 0.88])
ax.imshow(hs, extent=ext, cmap='Greys_r', vmin=0, vmax=1.3, origin='upper' if lat[0] > lat[-1] else 'lower', interpolation='nearest')
ax.imshow(np.ma.masked_where(~inside, E), extent=ext, cmap=cmap, norm=norm, alpha=0.78, origin='upper' if lat[0] > lat[-1] else 'lower', interpolation='nearest')
for prt in nepal: ax.plot(prt[:, 0], prt[:, 1], color='0.25', lw=0.5, ls=(0, (4, 2)))
for prt in basin: ax.plot(prt[:, 0], prt[:, 1], color='k', lw=0.9)
OI = {'419.1': '#E69F00', '438': '#56B4E9', '439.7': '#009E73', '445': '#CC79A7', '447': '#D55E00', '450': '#000000'}
for k, s in enumerate(sids):
    m = ((bit >> k) & 1).astype(float); ax.contour(lon, lat, m, levels=[0.5], colors=[OI[s]], linewidths=1.3 if s != '450' else 0.9, linestyles=['solid' if s != '450' else (0, (2, 1.5))])
sel = pd.read_csv(P + r'\04_Processed_Data\station_selection_expanded_2026-12-20\station_selection_all271.csv', dtype={'index_number': str})
sel = sel[sel.selected_primary | sel.selected_sensitivity_near_boundary].copy(); a2 = sel.index_number.isin(['806', '833'])   # amendment A2 coordinates
sel['plat'] = np.where(a2, sel.lat, sel.list_lat); sel['plon'] = np.where(a2, sel.lon, sel.list_lon)
sel['lee'] = sel.list_district.isin(['Mustang', 'Manang']) | sel.index_number.isin(['806', '833'])
for _, r in sel.iterrows():
    if r.selected_primary: ax.plot(r.plon, r.plat, marker='s' if r.lee else '^', ms=3.6, mfc='#E69F00' if r.lee else 'white', mec='k', mew=0.5, zorder=5)
    else: ax.plot(r.plon, r.plat, marker='^', ms=3.4, mfc='0.45', mec='k', mew=0.5, zorder=5)
LAB = {'601': 'Jomsom', '625': 'Dhakarjhong', '633': 'Chhoser', '820': 'Manang Bhot', '806': 'Larke Samdo', '814': 'Lumle', '824': 'Sikles', '804': 'Pokhara', '902': 'Rampur', '624': 'Samar Gaun', '833': 'Chhekampar', '607': 'Lete'}
OFFS = {'601': (-24, 3), '624': (4, 2), '625': (4, -6), '804': (4, -7), '814': (-22, 3)}
for _, r in sel[sel.index_number.isin(list(LAB))].iterrows():
    ax.annotate(LAB[r.index_number], (r.plon, r.plat), xytext=OFFS.get(r.index_number, (3, 2)), textcoords='offset points', fontsize=7, zorder=6, path_effects=[matplotlib.patheffects.withStroke(linewidth=1.4, foreground='white')])
import re  # the metadata CSV has an unquoted comma in one free-text field; take ID and the first decimal-degree pair per line
hq = []
for ln in open(P + r'\04_Processed_Data\discharge_inventory\station_metadata_table.csv', encoding='utf-8-sig').read().splitlines()[1:]:
    m = re.search(r',(2[6-9]\.\d{4,6}),(8[2-6]\.\d{4,6}),', ln)
    if m: hq.append(dict(station_index_ID=ln.split(',')[1], lat_deg=float(m.group(1)), lon_deg=float(m.group(2))))
hq = pd.DataFrame(hq); assert len(hq) == 6 and set(hq.station_index_ID) == set(sids), hq
for _, r in hq.iterrows():
    ax.plot(r.lon_deg, r.lat_deg, marker='s', ms=4.2, mfc=OI[r.station_index_ID], mec='k', mew=0.6, zorder=5)
    ax.annotate(r.station_index_ID, (r.lon_deg, r.lat_deg), xytext={'447': (-14, 4), '450': (4, 3)}.get(r.station_index_ID, (3, -7)), textcoords='offset points', fontsize=7, fontweight='bold', zorder=6, path_effects=[matplotlib.patheffects.withStroke(linewidth=1.4, foreground='white')])
ax.set_xlim(82.8, 85.9); ax.set_ylim(27.25, 29.45); ax.set_aspect(1 / np.cos(np.radians(28.35)))
ax.set_xticks(np.arange(83, 86, 0.5)); ax.set_yticks(np.arange(27.5, 29.5, 0.5)); ax.set_xticklabels([f'{v:.1f}°E' for v in np.arange(83, 86, 0.5)]); ax.set_yticklabels([f'{v:.1f}°N' for v in np.arange(27.5, 29.5, 0.5)])
# scale bar (50 km at 27.45N) and north arrow
km = 50 / (111.32 * np.cos(np.radians(27.45))); ax.plot([82.95, 82.95 + km], [27.36, 27.36], color='k', lw=2, solid_capstyle='butt'); ax.text(82.95 + km / 2, 27.385, '50 km', ha='center', fontsize=7)
ax.annotate('N', xy=(85.78, 29.38), xytext=(85.78, 29.2), ha='center', fontsize=7, fontweight='bold', arrowprops=dict(arrowstyle='-|>', lw=0.8, color='k'))
# legend panel
lg = fig.add_axes([0.745, 0.30, 0.25, 0.66]); lg.axis('off')
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
h = [Patch(fc=cmap(i), ec='none', alpha=0.78, label=labels[i]) for i in range(7)]
h += [Line2D([], [], color='k', lw=0.9, label='Basin polygon (Nepal side)'), Line2D([], [], color='0.25', lw=0.5, ls=(0, (4, 2)), label='National border')]
h += [Line2D([], [], color=OI[s], lw=1.3, label=f'Catchment {s}') for s in sids[:5]] + [Line2D([], [], color='k', lw=0.9, ls=(0, (2, 1.5)), label='Catchment 450 (nested)')]
h += [Line2D([], [], marker='^', ls='', ms=4.2, mfc='white', mec='k', label='Gauge, windward (54)'), Line2D([], [], marker='s', ls='', ms=4.0, mfc='#E69F00', mec='k', label='Gauge, trans-Himalayan (10)'), Line2D([], [], marker='^', ls='', ms=4.2, mfc='0.7', mec='k', label='Gauge, near boundary (12)'), Line2D([], [], marker='s', ls='', ms=4.2, mfc='0.6', mec='k', label='Hydrometric station')]
lg.legend(handles=h, loc='upper left', frameon=False, fontsize=7, title='Elevation band (m a.s.l.)', title_fontsize=7, alignment='left', handlelength=1.5, handletextpad=0.5)
fig.savefig(OUT + r'\Fig1_study_area_map.png'); fig.savefig(OUT + r'\Fig1_study_area_map.pdf'); plt.close(fig)
print('in-basin gauges', int(sel.selected_primary.sum()), 'leeward', int((sel.selected_primary & sel.lee).sum()), 'sensitivity', int(sel.selected_sensitivity_near_boundary.sum()), 'hydrometric', len(hq))
