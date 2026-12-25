"""R60: refined figures of the manuscript (Figure_1-6, Figure_S1-S3); replaces R54. Figure_5 (elevation and product layers) is new and reads the R59 tables.
Reads existing result tables only (read-only); no statistic is recomputed except medians and the intercept of the plotted RMA line.
Width 17.0 cm exactly, Arial, >= 7.5 pt; vector PDF (fonttype 42), 600 dpi PNG and LZW TIFF.
Usage: python -I r60_manuscript_figures.py <out_dir> [figure names, e.g. Figure_1 Figure_S2]"""
import sys, os, struct
sys.dont_write_bytecode = True
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib.patheffects as pe
from matplotlib.colors import BoundaryNorm, ListedColormap, LinearSegmentedColormap, LogNorm, to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, FancyBboxPatch
from matplotlib.path import Path
from matplotlib.ticker import FuncFormatter, NullFormatter, NullLocator
from scipy.ndimage import median_filter
from PIL import Image

import os as _gr_os; GANDAKI_ROOT = _gr_os.environ.get('GANDAKI_ROOT', _gr_os.path.normpath(_gr_os.path.join(_gr_os.path.dirname(_gr_os.path.abspath(__file__)), '..', '..', 'data')))  # code-release edit: configurable project root
P = GANDAKI_ROOT
IN = P + r'\04_Processed_Data\expanded_eval_2011_2022_2026-12-20'
SEC = P + r'\04_Processed_Data\expanded_eval_1981_2022_secondary_2026-12-20'
OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=True)
ONLY = set(sys.argv[2:])
CM = 1 / 2.54; W = 17.0
CW, CL = '#0072B2', '#E69F00'; INK = '#1A1A1A'; EDGE = '#222222'; GUIDE = '#8C8C8C'
C_GAUGE, C_RNL, C_SAT = '#5A5A5A', '#44AA99', '#A8D8CF'
plt.rcParams.update({
    'font.family': 'Arial', 'font.size': 8, 'axes.labelsize': 8, 'xtick.labelsize': 8, 'ytick.labelsize': 8, 'legend.fontsize': 8,
    'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'xtick.minor.width': 0.4, 'ytick.minor.width': 0.4,
    'xtick.major.size': 3, 'ytick.major.size': 3, 'xtick.minor.size': 1.8, 'ytick.minor.size': 1.8, 'axes.labelpad': 3.5,
    'axes.spines.top': False, 'axes.spines.right': False, 'text.color': INK, 'axes.labelcolor': INK, 'xtick.color': INK, 'ytick.color': INK,
    'axes.edgecolor': INK, 'legend.frameon': False, 'legend.handletextpad': 0.4, 'savefig.dpi': 600, 'figure.dpi': 100,
    'pdf.fonttype': 42, 'ps.fonttype': 42, 'axes.unicode_minus': True, 'mathtext.default': 'regular'})
HALO = [pe.withStroke(linewidth=1.8, foreground='white')]
report = []


def say(*a):
    s = ' '.join(str(x) for x in a); report.append(s); print(s)


def new_fig(h): return plt.figure(figsize=(W * CM, h * CM))


def axcm(fig, l, b, w, h, **k):
    H = fig.get_size_inches()[1] / CM
    return fig.add_axes([l / W, b / H, w / W, h / H], **k)


def letter(fig, s, x, y):
    H = fig.get_size_inches()[1] / CM
    fig.text(x / W, y / H, f'({s})', fontsize=9, fontweight='bold', ha='left', va='bottom')


def log_ticks(axis, ticks):
    axis.set_minor_locator(NullLocator()); axis.set_ticks(ticks); axis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:,g}')); axis.set_minor_formatter(NullFormatter())


def swarm(pos_cm, d, maxoff):
    """Greedy bee-swarm: offsets (cm) that keep marker centres d cm apart where possible, within +/- maxoff."""
    pos_cm = np.asarray(pos_cm, float); off = np.zeros(len(pos_cm)); done = []
    cand = [0.0]
    for k in range(1, int(maxoff / (d / 4)) + 1): cand += [k * d / 4, -k * d / 4]
    for i in np.argsort(pos_cm):
        best = None
        for c in cand:
            m = min([np.hypot(pos_cm[i] - pos_cm[j], c - off[j]) for j in done], default=9)
            if m >= d: best = c; break
            if best is None or m > bm: best, bm = c, m
        off[i] = best; done.append(i)
    return off


def save(fig, name):
    """Overlap / clipping / size check on the text, then write PDF, PNG, TIFF."""
    fig.canvas.draw(); rn = fig.canvas.get_renderer(); fb = fig.bbox; T = []
    for t in fig.findobj(matplotlib.text.Text):
        if not t.get_visible() or not t.get_text().strip(): continue
        ax = t.axes
        if t.get_fontsize() < 7.5: say('  !! small text', name, repr(t.get_text()), t.get_fontsize())
        b = matplotlib.text.Text.get_window_extent(t, rn)   # text box only, without leader line
        if getattr(t, '_skip', False): continue
        if b.x0 < fb.x0 + 1 or b.x1 > fb.x1 - 1 or b.y0 < fb.y0 + 0.5 or b.y1 > fb.y1 - 0.5: say('  !! text off page', name, repr(t.get_text()))
        T.append((t, b))
    for i in range(len(T)):
        for j in range(i + 1, len(T)):
            a, b = T[i][1], T[j][1]
            if a.x0 < b.x1 and b.x0 < a.x1 and a.y0 < b.y1 and b.y0 < a.y1: say('  !! text overlap', name, repr(T[i][0].get_text()), '/', repr(T[j][0].get_text()))
    for ax in fig.axes:   # markers under text
        for ln in ax.lines:
            if ln.get_marker() in (None, 'None', '', ' ') or not len(ln.get_xdata()): continue
            xy = ln.get_transform().transform(np.c_[ln.get_xdata(), ln.get_ydata()].astype(float)); r = ln.get_markersize() / 2 * fig.dpi / 72
            for t, b in T:
                for x, y in xy:
                    if b.x0 - r * .8 < x < b.x1 + r * .8 and b.y0 + 1 - r * .5 < y < b.y1 - 1 + r * .5: say('  !! marker under text', name, repr(t.get_text()))
    f = os.path.join(OUT, name); fig.savefig(f + '.pdf'); fig.savefig(f + '.png', facecolor='white')
    im = Image.open(f + '.png').convert('RGB'); im.save(f + '.png', dpi=(600, 600)); im.save(f + '.tiff', compression='tiff_lzw', dpi=(600, 600)); plt.close(fig)
    say(f'{name}: {W} x {fig.get_size_inches()[1] / CM:.1f} cm, {im.size[0]} x {im.size[1]} px')


# ---------------------------------------------------------------- shared data
S = pd.read_csv(IN + r'\r30_gradient\station_mean_annual_obs_vs_chirps.csv', dtype={'index': str})
S = S[S.in_primary].set_index('station_uid'); S['lee'] = S.setting.str.startswith('trans')
S['short'] = S['name'].replace({'Ranipauwa (Muktinath)': 'Muktinath'})
assert len(S) == 64 and (~S.lee).sum() == 54 and S.lee.sum() == 10
UID = S.index; LEE = S.lee.values
B = pd.read_csv(IN + r'\r10b_bootstrap\station_level_year_block_bootstrap.csv'); B = B[B.in_primary16]
sel = pd.read_csv(P + r'\metadata\figure_gauge_coordinates_76.csv', dtype={'index_number': str})
sel = sel[sel.selected_primary | sel.selected_sensitivity_near_boundary].copy()
a2 = sel.index_number.isin(['806', '833'])   # amended coordinates for these two gauges, others from the DHM station list
sel['plat'] = np.where(a2, sel.lat, sel.list_lat); sel['plon'] = np.where(a2, sel.lon, sel.list_lon)
G = S.join(sel.set_index('index_number')[['plat', 'plon', 'selected_primary']], on='index'); assert G.plat.notna().all() and G.selected_primary.all()
NEAR = sel[sel.selected_sensitivity_near_boundary & ~sel.selected_primary]; assert len(NEAR) == 12


def gauge_handles(ms=4.6, n=True):
    return [Line2D([], [], ls='', marker='o', ms=ms, mfc=CW, mec=EDGE, mew=0.4, label='Windward gauges (54)' if n else 'Windward'),
            Line2D([], [], ls='', marker='s', ms=ms, mfc=CL, mec=EDGE, mew=0.4, label='Trans-Himalayan gauges (10)' if n else 'Trans-Himalayan')]


def pts(ax, x, y, lee=None, ms=4.2, alpha=1.0, mew=0.4, z=3):
    lee = LEE if lee is None else lee; x, y = np.asarray(x), np.asarray(y)
    ax.plot(x[~lee], y[~lee], ls='', marker='o', ms=ms, mfc=CW, mec=EDGE, mew=mew, alpha=alpha, zorder=z)
    ax.plot(x[lee], y[lee], ls='', marker='s', ms=ms, mfc=CL, mec=EDGE, mew=mew, alpha=alpha, zorder=z + 0.1)


def names(ax, d, X, Y, pos):
    """Direct labels. pos: short name -> (x, y, ha[, relpos]) in data coordinates; relpos is where the leader line leaves the text box, None = no leader line."""
    for _, q in d.iterrows():
        tx, ty, h, *rel = pos[q.short]; rel = rel[0] if rel else ({'left': 0, 'right': 1, 'center': 0.5}[h], 0.5)
        ar = None if rel is None else dict(arrowstyle='-', lw=0.5, color='#555555', shrinkA=1.5, shrinkB=2.4, relpos=rel, patchA=None)
        ax.annotate(q.short, (q[X], q[Y]), xytext=(tx, ty), textcoords='data', ha=h, va='center', fontsize=8, zorder=6, path_effects=HALO, arrowprops=ar)


def read_shp_parts(fn):
    d = open(fn, 'rb').read(); i = 100; parts_all = []
    while i < len(d):
        clen = struct.unpack('>i', d[i + 4:i + 8])[0]; rec = d[i + 8:i + 8 + clen * 2]; i += 8 + clen * 2
        if struct.unpack('<i', rec[:4])[0] not in (5, 15): continue
        npart, npt = struct.unpack('<ii', rec[36:44]); idx = list(struct.unpack('<%di' % npart, rec[44:44 + 4 * npart])) + [npt]
        q = np.array(struct.unpack('<%dd' % (2 * npt), rec[44 + 4 * npart:44 + 4 * npart + 16 * npt])).reshape(-1, 2)
        parts_all += [q[idx[k]:idx[k + 1]] for k in range(npart)]
    return parts_all


_geo = None


def geo():
    global _geo
    if _geo: return _geo
    z = np.load(P + r'\04_Processed_Data\d9_topology_verification\run_270m_fifo\grid_products.npz'); E = z['elev_m'].astype(float); lon, lat = z['lon_c'], z['lat_c']
    if lat[0] < lat[-1]: lat = lat[::-1]; E = E[::-1]
    E = median_filter(E, size=5)   # display only: removes speckle from voids in the elevation model on steep slopes
    basin = read_shp_parts(P + r'\01_Raw_Data\05_Other_Data\gandaki_basin.shp'); nepal = read_shp_parts(P + r'\01_Raw_Data\05_Other_Data\Nepal_Boundary\Nepal.shp')
    LO, LA = np.meshgrid(lon, lat); inside = Path(basin[0]).contains_points(np.c_[LO.ravel(), LA.ravel()]).reshape(E.shape)
    dy = 0.0025 * 111320.0; dx = dy * np.cos(np.radians(lat))[:, None]; gy, gx = np.gradient(E); gx, gy = gx / dx, -gy / dy
    sl = np.arctan(np.hypot(gx, gy)); asp = np.arctan2(-gx, gy); az, alt = np.radians(315), np.radians(45)   # hillshade as in r48
    hs = np.clip(np.sin(alt) * np.cos(sl) + np.cos(alt) * np.sin(sl) * np.cos(az - asp), 0, 1)
    _geo = dict(E=E, lon=lon, lat=lat, basin=basin, nepal=nepal, inside=inside, hs=hs, ext=[lon.min() - .00125, lon.max() + .00125, lat.min() - .00125, lat.max() + .00125])
    return _geo


XL, YL = (82.82, 85.92), (27.24, 29.42); ASP = 1 / np.cos(np.radians(28.35)); MAPR = (YL[1] - YL[0]) * ASP / (XL[1] - XL[0])


def degree_ticks(ax, xt, yt, f='{:.1f}'):
    ax.set_xlim(XL); ax.set_ylim(YL); ax.set_xticks(xt); ax.set_yticks(yt); ax.set_xticklabels([f.format(v) + '°E' for v in xt]); ax.set_yticklabels([f.format(v) + '°N' for v in yt])
    ax.spines[['top', 'right']].set_visible(True)


# ---------------------------------------------------------------- Figure 1
def rivers(min_km2=900):
    """River lines traced on the 270 m elevation model: cells draining more than min_km2, joined along the flow directions."""
    z = np.load(P + r'\04_Processed_Data\d9_topology_verification\run_270m_fifo\grid_products.npz'); acc, tgt, lon, lat = z['acc_km2'], z['flow_target_flat'], z['lon_c'], z['lat_c']; nc = len(lon)
    main = acc >= min_km2; up = np.zeros(acc.size, bool); f = np.flatnonzero(main.ravel()); t = tgt.ravel()[f]; ok = t >= 0; up[t[ok]] = True
    heads = [i for i in f if not up[i]]; seen = set(); out = []
    for q in sorted(heads, key=lambda i: -acc.ravel()[i]):
        line = [q]
        while True:
            n = int(tgt.ravel()[line[-1]])
            if n < 0: break
            line.append(n)
            if n in seen: break
            seen.add(n)
        seen.add(q); a = np.array(line); xy = np.c_[lon[a % nc], lat[a // nc]]
        if len(a) > 25:
            k = np.ones(7) / 7; pad = lambda v: np.convolve(np.r_[[v[0]] * 3, v, [v[-1]] * 3], k, 'valid'); xy = np.c_[pad(xy[:, 0]), pad(xy[:, 1])]; out.append((xy, float(acc.ravel()[a].max())))
    return out


def figure_1():
    g = geo(); mw = 11.9; mh = mw * MAPR; H = mh + 0.95; fig = new_fig(H); ax = axcm(fig, 1.2, 0.6, mw, mh)
    cols = ['#9CC5A1', '#B9D5AE', '#D2E0B8', '#E6E8C6', '#EFE6CC', '#EDE0D4', '#FAFAFA']
    lab = ['< 500', '500–1,000', '1,000–1,500', '1,500–2,000', '2,000–3,000', '3,000–4,000', '≥ 4,000']
    band = np.digitize(g['E'], [500, 1000, 1500, 2000, 3000, 4000]); rgb = np.array([to_rgb(c) for c in cols])[band]
    rgb = rgb * np.clip(0.66 + 0.47 * g['hs'], 0, 1.0)[..., None]; rgb[~g['inside']] = 1.0
    ax.set_facecolor('white'); ax.imshow(np.clip(rgb, 0, 1), extent=g['ext'], origin='upper', interpolation='bilinear', aspect=ASP)
    clip = matplotlib.patches.PathPatch(Path(np.vstack(g['basin']), np.concatenate([np.r_[1, np.full(len(q) - 1, 2)] for q in g['basin']])), transform=ax.transData)
    for xy, amax in rivers(): ln, = ax.plot(xy[:, 0], xy[:, 1], color='#3E7CB1', lw=0.9, zorder=1.8, solid_capstyle='round', solid_joinstyle='round'); ln.set_clip_path(clip)
    for q in g['nepal']: ax.plot(q[:, 0], q[:, 1], color='#777777', lw=0.6, ls=(0, (5, 2.5)), zorder=2)
    for q in g['basin']: ax.plot(q[:, 0], q[:, 1], color='#111111', lw=0.9, zorder=2.1)
    ax.plot(NEAR.plon, NEAR.plat, ls='', marker='^', ms=3.8, mfc='white', mec='#555555', mew=0.6, zorder=3)
    pts(ax, G.plon, G.plat, ms=4.4, mew=0.5, z=4)
    pos = {'Chhoser': (83.98, 29.16, 'center', None), 'Samar Gaun': (83.86, 28.964, 'left', None), 'Muktinath': (83.91, 28.816, 'left', None), 'Dhakarjhong': (83.36, 29.03, 'right'),
           'Jomsom': (83.36, 28.93, 'right'), 'Thakmarpha': (83.36, 28.83, 'right'), 'Lete': (83.555, 28.633, 'right', None), 'Manang Bhot': (84.07, 28.666, 'left', None),
           'Larke Samdo': (84.72, 28.80, 'left', (0.1, 0)), 'Chhekampar': (85.24, 28.56, 'left'), 'Lumle': (83.875, 28.312, 'left', None), 'Sikles': (84.15, 28.358, 'left', None), 'Pokhara': (84.03, 28.195, 'left', None)}
    L = G[G.lee | G['index'].isin(['814', '824', '804'])].copy(); L['short'] = L.short.replace({'Pokhara Airport': 'Pokhara'}); assert len(L) == 13
    pts(ax, L.plon[~L.lee], L.plat[~L.lee], L.lee[~L.lee].values, ms=4.4, mew=0.5, z=4.5)
    names(ax, L, 'plon', 'plat', pos)
    for nm, px, py, tx, ty, h in (('Dhaulagiri I', 83.4875, 28.6967, 83.46, 28.765, 'right'), ('Annapurna I', 83.8203, 28.5956, 83.87, 28.583, 'left'), ('Manaslu', 84.5597, 28.5497, 84.52, 28.5497, 'right')):
        ax.plot([px], [py], ls='', marker='x', ms=4.2, mew=1.1, color='#8B1A1A', zorder=4.2); ax.text(tx, ty, nm, ha=h, va='center', fontsize=7.5, color='#8B1A1A', path_effects=HALO, zorder=6)
    for nm, tx, ty, rot in RIVER_NAMES: ax.text(tx, ty, nm, rotation=rot, ha='center', va='center', fontsize=7.5, fontstyle='italic', color='#2A5F8F', path_effects=HALO, zorder=5)
    degree_ticks(ax, np.arange(83, 86, 0.5), np.arange(27.5, 29.5, 0.5)); ax.tick_params(top=True, right=True)
    km = 25 / (111.32 * np.cos(np.radians(27.4))); x0, y0 = 85.30, 27.33
    for k, fc in ((0, 'k'), (1, 'white')): ax.add_patch(plt.Rectangle((x0 + k * km, y0), km, 0.018, fc=fc, ec='k', lw=0.5, zorder=5))
    for k, s in ((0, '0'), (1, '25'), (2, '50 km')): ax.text(x0 + k * km, y0 + 0.03, s, ha='center', va='bottom')
    ax.annotate('', xy=(85.80, 29.35), xytext=(85.80, 29.17), arrowprops=dict(arrowstyle='-|>,head_width=0.18,head_length=0.4', lw=0.9, color='k', shrinkA=0, shrinkB=0)); ax.text(85.80, 29.155, 'N', ha='center', va='top', fontweight='bold')
    x = (1.2 + mw + 0.3) / W; top = (0.6 + mh) / H; h1 = gauge_handles(4.6); h1[0].set_label('Windward (54)'); h1[1].set_label('Trans-Himalayan (10)')
    h1 += [Line2D([], [], ls='', marker='^', ms=4.0, mfc='white', mec='#555555', mew=0.6, label='Near boundary (12)')]
    k = dict(loc='upper left', borderaxespad=0, borderpad=0, alignment='left', title_fontproperties=dict(weight='bold', size=8), labelspacing=0.5)
    fig.legend(handles=h1, title='Rain gauges', bbox_to_anchor=(x, top), handlelength=1.4, **k)
    fig.legend(handles=[Patch(fc=c, ec='#777777', lw=0.4, label=l) for c, l in zip(cols, lab)][::-1], title='Elevation (m a.s.l.)', bbox_to_anchor=(x, top - 2.3 / H), handlelength=1.4, handleheight=1.0, **k)
    fig.legend(handles=[Line2D([], [], color='#111111', lw=0.9, label='Study area'), Line2D([], [], color='#777777', lw=0.6, ls=(0, (5, 2.5)), label='National border'), Line2D([], [], color='#3E7CB1', lw=0.9, label='Main rivers'), Line2D([], [], ls='', marker='x', ms=4.2, mew=1.1, color='#8B1A1A', label='Peak > 8,000 m')],
               title='Other features', bbox_to_anchor=(x, top - 6.2 / H), handlelength=1.7, **k)
    save(fig, 'Figure_1')


RIVER_NAMES = [('Kali Gandaki', 83.90, 27.805, 0), ('Marsyangdi', 84.565, 28.35, 0), ('Budhi Gandaki', 85.10, 28.25, 0), ('Trishuli', 85.345, 27.985, 0), ('Narayani', 84.035, 27.622, 0)]


# ---------------------------------------------------------------- Figure 2
def figure_2():
    """Method flowchart: black and white, title strip plus left-aligned lines, straight connectors."""
    H = 10.2; fig = new_fig(H); ax = axcm(fig, 0, 0, W, H); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis('off')
    K = '#000000'; LW = 0.6; X0 = 0.15; gap = 0.5; w = (W - 2 * X0 - 2 * gap) / 3; hT = 0.50; lh = 0.40
    X = [X0 + i * (w + gap) for i in range(3)]

    def box(x, top, h, title, lines):
        ax.add_patch(plt.Rectangle((x, top - h), w, h, fc='white', ec=K, lw=LW)); ax.add_patch(plt.Rectangle((x, top - hT), w, hT, fc='#E8E8E8', ec=K, lw=LW))
        ax.text(x + w / 2, top - hT / 2 - 0.01, title, ha='center', va='center', fontweight='bold')
        y0 = top - hT - (h - hT) / 2 + (len(lines) - 1) * lh / 2
        for i, s in enumerate(lines): ax.text(x + 0.22, y0 - i * lh, s, ha='left', va='center')

    def band(top, h, bold, s):
        ax.add_patch(plt.Rectangle((X0, top - h), W - 2 * X0, h, fc='white', ec=K, lw=LW))
        from matplotlib.offsetbox import AnnotationBbox, HPacker, TextArea
        pk = HPacker(children=[TextArea(bold, textprops=dict(fontweight='bold', fontsize=8)), TextArea(s, textprops=dict(fontsize=8))], pad=0, sep=4, align='baseline')
        ax.add_artist(AnnotationBbox(pk, (W / 2, top - h / 2), frameon=False, pad=0))

    def arrow(x, y0, y1): ax.annotate('', xy=(x, y1), xytext=(x, y0), arrowprops=dict(arrowstyle='-|>,head_width=0.13,head_length=0.28', lw=LW, color=K, shrinkA=0, shrinkB=0))

    h1, hb, h3, h4, g = 2.25, 0.70, 2.25, 1.85, 0.55; y1 = H - 0.12; y2 = y1 - h1 - g; y3 = y2 - hb - g; y4 = y3 - h3 - g; y5 = y4 - h4 - g
    box(X[0], y1, h1, 'DHM rain gauges', ['64 gauges, daily, 2011–2022', '54 windward, 10 trans-Himalayan', 'Suspect values removed by three', 'quality-control rules'])
    box(X[1], y1, h1, 'CHIRPS v3, rnl (main analysis)', ['Daily, 0.05°, 2011–2022', 'Five-day totals split into days', 'with the ERA5 reanalysis'])
    box(X[2], y1, h1, 'CHIRPS v3, sat (comparison)', ['Daily, 0.05°, 2011–2022', 'Same five-day totals split into', 'days with IMERG satellite rainfall'])
    band(y2, hb, 'Pairing:', 'each gauge with the CHIRPS cell that contains it, on the same date')
    box(X[0], y3, h3, 'Agreement', ['Correlation, relative bias, KGE', 'Daily, 3-day, five-day, monthly', 'and annual totals', 'Monthly anomalies'])
    box(X[1], y3, h3, 'Wet–dry contrast', ['CHIRPS/gauge ratio of mean', 'annual precipitation', 'Regression slope between', 'log CHIRPS and log gauge totals'])
    box(X[2], y3, h3, 'Wet days (≥ 1 mm)', ['Ratio of wet-day frequency', 'Ratio of mean wet-day amount', 'rnl compared with sat'])
    box(X[0], y4, h4, 'Sensitivity tests', ['One-day shift', 'Mean of 3 × 3 cells', 'Quality-control rules'])
    box(X[1], y4, h4, 'Sensitivity tests', ['Undercatch; neighbouring cells', 'Slope method; elevation bands', 'Climatology and satellite steps'])
    box(X[2], y4, h4, 'Sensitivity tests', ['Averages of two nearby gauges', 'Five-day periods with matching', 'totals; 2 mm threshold'])
    band(y5, hb, 'Uncertainty:', '95% bootstrap intervals from resampling years and gauges')
    for x in X:
        xc = x + w / 2
        for top, h, nxt in ((y1, h1, y2), (y2, hb, y3), (y3, h3, y4), (y4, h4, y5)): arrow(xc, top - h, nxt)
    say('Figure_2 lowest edge (cm):', round(y5 - hb, 2)); save(fig, 'Figure_2')


# ---------------------------------------------------------------- elevation panels
def elev_panel(ax, metric, xlabel, clip_lo=None, medline=True):
    d = B[B.metric == metric].set_index('station_uid').loc[UID]; assert len(d) == 64; el = S.elev_m.values
    off = d.point.values < clip_lo if clip_lo is not None else np.zeros(64, bool)
    for lee, c in ((False, CW), (True, CL)):
        m = (LEE == lee) & ~off; ax.hlines(el[m], d.p2_5.values[m], d.p97_5.values[m], color=c, lw=0.7, alpha=0.45, zorder=2)
    pts(ax, d.point.values[~off], el[~off], LEE[~off], ms=4.0)
    if medline: ax.axvline(d.point.median(), color='#333333', lw=0.8, ls=(0, (4, 2)), zorder=1)
    ax.set_ylim(0, 4100); ax.set_yticks(range(0, 4001, 1000)); ax.set_yticklabels([f'{v:,}' for v in range(0, 4001, 1000)]); ax.set_xlabel(xlabel)
    return d, off


def box(ax, v, x, w):
    ax.boxplot(v, positions=[x], widths=w, showfliers=False, whis=(5, 95), patch_artist=True, manage_ticks=False, boxprops=dict(fc='#EFEFEF', ec='#444444', lw=0.7), whiskerprops=dict(color='#444444', lw=0.7), capprops=dict(color='#444444', lw=0.7), medianprops=dict(color='k', lw=1.5))


def figure_3():
    H = 13.0; fig = new_fig(H); a = axcm(fig, 1.45, 8.35, 15.4, 4.1); b = axcm(fig, 1.45, 1.85, 7.2, 4.7); c = axcm(fig, 9.65, 1.85, 7.2, 4.7)
    M = pd.read_csv(IN + r'\r10_core\primary_station_wide_metrics.csv').set_index('station_uid').loc[UID]
    J = pd.read_csv(IN + r'\r40_referee_robustness\d_seasonal_daily_r.csv').set_index('station_uid').loc[UID]
    Q = pd.read_csv(IN + r'\r33_robustness\P1_pentad_vs_daily_by_station.csv').set_index('station_uid').loc[UID]
    assert np.allclose(J.daily_r_all, M.daily_r) and np.allclose(Q.daily_r, M.daily_r)
    cols = [('Daily,\nJun–Sep', J.daily_r_JJAS, .29), ('Daily,\nall year', M.daily_r, .44), ('3-day', M['3day_r'], .61), ('Five-day', Q.pentad_r, .67), ('Monthly', M.monthly_r, .88), ('Monthly\nanomaly', M.monthly_anom_r, .51), ('Annual', M.annual_r, .52)]
    y0, y1 = -0.35, 1.0; a.set_ylim(y0, y1); a.set_xlim(-0.88, 6.55); ucm = 15.4 / 7.43; vcm = 4.1 / (y1 - y0)
    for y in np.arange(-0.2, 1.01, 0.2): a.axhline(y, color='#BDBDBD' if abs(y) < 1e-9 else '#EDEDED', lw=0.6, zorder=0)
    for i, (l, v, e) in enumerate(cols):
        assert v.notna().all() and len(v) == 64 and v.min() > y0 and v.max() < y1
        box(a, v, i - 0.28, 0.20); o = swarm(v.values * vcm, 0.105, 0.62) / ucm; pts(a, i + 0.16 + o, v.values, ms=2.9, mew=0.2)
        a.text(i, 1.035, f'{v.median():.2f}', ha='center', va='bottom', fontweight='bold'); say(f'Fig3a {l!r}: median {v.median():.4f} (expected {e})', '' if round(v.median(), 2) == e else '!! DIFFERS')
    a.text(-0.85, 1.035, 'Median', ha='left', va='bottom')
    a.set_xticks(range(7)); a.set_xticklabels([l for l, _, _ in cols]); a.tick_params(axis='x', length=0, pad=4); a.set_yticks(np.arange(-0.2, 1.01, 0.2)); a.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v + 0:.1f}'.replace('-0.0', '0.0').replace('-', '−'))); a.set_ylabel('Correlation')
    d, _ = elev_panel(b, 'daily_r', 'Daily correlation'); b.set_xlim(0.1, 0.6); b.set_ylabel('Gauge elevation (m a.s.l.)')
    d, _ = elev_panel(c, 'monthly_anom_r', 'Monthly anomaly correlation'); c.set_xlim(-0.2, 0.9); c.set_xticks(np.arange(-0.2, 0.9, 0.2)); c.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:.1f}'.replace('-0.0', '0.0').replace('-', '−'))); c.set_yticklabels([])
    letter(fig, 'a', 0.1, 12.45); letter(fig, 'b', 0.1, 6.7); letter(fig, 'c', 9.0, 6.7)
    h = gauge_handles() + [Line2D([], [], color='#666666', lw=0.8, label='95% interval'), Line2D([], [], color='#333333', lw=0.8, ls=(0, (4, 2)), label='Median of 64 gauges')]
    fig.legend(handles=h, loc='lower center', ncol=4, bbox_to_anchor=(0.5, 0.05 / H), columnspacing=1.8, handlelength=1.6); save(fig, 'Figure_3')


# ---------------------------------------------------------------- Figure 4
def figure_4():
    g = geo(); mw = 7.75; mh = mw * MAPR; H = 13.9; top = H - 0.55; fig = new_fig(H)
    a = axcm(fig, 1.0, top - mh, mw, mh); s = 6.35; b = axcm(fig, W - 0.2 - s, top - s, s, s); c = axcm(fig, 2.75, 1.75, 14.05, 3.2)
    a.set_facecolor('white'); a.imshow(np.where(g['inside'][..., None], np.clip(0.82 + 0.20 * g['hs'], 0, 1)[..., None] * np.array(to_rgb('#F4F4F2')), 1.0), extent=g['ext'], origin='upper', aspect=ASP, interpolation='bilinear')
    for q in g['basin']: a.plot(q[:, 0], q[:, 1], color='#444444', lw=0.8, zorder=2)
    cm = LinearSegmentedColormap.from_list('brbu', ['#7F3B08', '#B35806', '#E0A15E', '#F7F7F7', '#7FB2D6', '#2B74B3', '#08306B']); lim = 3.2; nm = LogNorm(1 / lim, lim); assert G.ratio.between(1 / lim, lim).all()
    for i in np.argsort(np.abs(np.log(G.ratio.values))):
        r = G.iloc[i]; a.plot(r.plon, r.plat, ls='', marker='s' if r.lee else 'o', ms=4.8, mfc=cm(nm(r.ratio)), mec=EDGE, mew=0.5, zorder=3 + (1 if r.lee else 0))
    degree_ticks(a, [83, 84, 85], [28, 29], '{:.0f}')
    cx = axcm(fig, 1.6, top - mh - 1.0, mw - 1.2, 0.22); cb = fig.colorbar(matplotlib.cm.ScalarMappable(nm, cm), cax=cx, orientation='horizontal'); log_ticks(cx.xaxis, [0.4, 0.6, 1, 1.5, 2, 3]); cb.outline.set_linewidth(0.5); cx.spines[:].set_visible(False); cx.set_xlabel('CHIRPS/gauge ratio', labelpad=2)
    a.legend(handles=[Line2D([], [], ls='', marker='o', ms=4.8, mfc='white', mec=EDGE, mew=0.5, label='Windward'), Line2D([], [], ls='', marker='s', ms=4.8, mfc='white', mec=EDGE, mew=0.5, label='Trans-Himalayan')], loc='upper right', borderaxespad=0.4, handlelength=1.2, labelspacing=0.35)
    # (b)
    F = pd.read_csv(IN + r'\r40_referee_robustness\a_gradient_estimators.csv'); bb = F[(F.subset == 'windward54') & (F.estimator == 'RMA')].iloc[0].point
    Wd = S[~S.lee]; aa = np.log(Wd.chirps_mean_annual_mm).mean() - bb * np.log(Wd.obs_mean_annual_mm).mean(); x = np.array([100, 7000]); xw = np.array([Wd.obs_mean_annual_mm.min(), Wd.obs_mean_annual_mm.max()]); say(f'Fig4b windward RMA slope {bb:.4f} (expected 1.01)')
    b.plot(x, x, color='#777777', lw=0.8, ls=(0, (4, 2)), zorder=1.5); pts(b, S.obs_mean_annual_mm, S.chirps_mean_annual_mm, ms=4.2); b.plot(xw, np.exp(aa) * xw ** bb, color='k', lw=1.1, zorder=4)
    b.set_xscale('log'); b.set_yscale('log'); b.set_xlim(x); b.set_ylim(x)
    for A in (b.xaxis, b.yaxis): log_ticks(A, [100, 300, 1000, 3000])
    pos = {'Samar Gaun': (112, 575, 'left', (0.13, 0)), 'Manang Bhot': (125, 900, 'left', (0.75, 0)), 'Muktinath': (240, 335, 'right'), 'Chhoser': (330, 205, 'left'), 'Dhakarjhong': (640, 370, 'left'), 'Jomsom': (520, 275, 'left'),
           'Thakmarpha': (800, 500, 'left'), 'Larke Samdo': (290, 1420, 'left', (0.8, 0)), 'Chhekampar': (1560, 690, 'left'), 'Lete': (1470, 965, 'center', (0.5, 1))}
    names(b, S[S.lee], 'obs_mean_annual_mm', 'chirps_mean_annual_mm', pos); b.set_xlabel('Gauge precipitation (mm/yr)'); b.set_ylabel('CHIRPS precipitation (mm/yr)')
    b.legend(handles=[Line2D([], [], color='#777777', lw=0.8, ls=(0, (4, 2)), label='1:1 line'), Line2D([], [], color='k', lw=1.1, label=f'Windward fit, slope {bb:.2f}')], loc='upper left', borderaxespad=0.1, handlelength=1.8, labelspacing=0.3)
    # (c)
    X = pd.read_csv(IN + r'\r57_bootstrap_50000\a_leeward_excess_and_ratios.csv'); xl = (0.4, 3.5); yl = (-0.55, 1.5); xcm = 14.05 / np.log(xl[1] / xl[0]); ycm = 3.2 / (yl[1] - yl[0])
    c.set_xscale('log'); c.set_xlim(xl); c.set_ylim(yl); c.axvline(1, color=GUIDE, lw=0.7, zorder=0)
    for yy, lee, key, e in ((1, False, 'windward median CHIRPS/gauge ratio', 1.00), (0, True, 'leeward median CHIRPS/gauge ratio', 1.36)):
        q = X[X.stat.str.startswith(key)].iloc[0]; v = S.ratio[S.lee == lee].values; assert np.isclose(np.exp(np.median(np.log(v))), q.point)
        o = swarm(np.log(v) * xcm, 0.155, 0.40) / ycm; pts(c, v, yy + 0.05 + o, np.full(len(v), lee), ms=4.0)
        c.text(max(q.year_hi, q.station_hi) * 1.025, yy - 0.385, f'{q.point:.2f}', ha='left', va='center', fontweight='bold')
        for dy, l, h, k in ((-0.33, q.year_lo, q.year_hi, 'k'), (-0.44, q.station_lo, q.station_hi, '#8A8A8A')):
            c.plot([l, h], [yy + dy] * 2, color=k, lw=1.5, solid_capstyle='butt', zorder=4); c.plot([q.point], [yy + dy], ls='', marker='D', ms=3.6, mfc=k, mec='white', mew=0.4, zorder=5)
        say(f'Fig4c {key}: median {q.point:.4f} (expected {e}); years {q.year_lo:.2f}-{q.year_hi:.2f}; gauges {q.station_lo:.2f}-{q.station_hi:.2f}')
    log_ticks(c.xaxis, [0.5, 0.75, 1, 1.5, 2, 3]); c.set_yticks([0.9, -0.1]); c.set_yticklabels(['Windward\n(54 gauges)', 'Trans-Himalayan\n(10 gauges)']); c.tick_params(axis='y', length=0); c.spines['left'].set_visible(False); c.set_xlabel('CHIRPS/gauge ratio')
    fig.legend(handles=gauge_handles(4.2, n=False) + [Line2D([], [], color='k', lw=1.5, marker='D', ms=3.6, mec='white', mew=0.4, label='Median, 95% interval (years)'), Line2D([], [], color='#8A8A8A', lw=1.5, marker='D', ms=3.6, mec='white', mew=0.4, label='Median, 95% interval (gauges)')],
               loc='lower center', ncol=4, bbox_to_anchor=(0.5, 0.05 / H), columnspacing=1.6, handlelength=1.8)
    letter(fig, 'a', 0.1, top + 0.1); letter(fig, 'b', W - 0.2 - s - 1.45, top + 0.1); letter(fig, 'c', 0.1, 4.95); save(fig, 'Figure_4')


# ---------------------------------------------------------------- Figure 5 (elevation and product layers)
def figure_5():
    R = P + r'\04_Processed_Data\layers_elevation_2026-12-25_B50000'; D = pd.read_csv(R + r'\layer_ratios_by_station.csv').set_index('station_uid').loc[UID]; E = pd.read_csv(R + r'\ratio_by_band.csv'); T = pd.read_csv(R + r'\layers_by_setting.csv'); assert np.allclose(D.ratio, S.ratio)
    H = 8.6; fig = new_fig(H); a = axcm(fig, 1.45, 2.0, 8.3, 6.0); b = axcm(fig, 11.2, 2.0, 5.6, 6.0); yl = (0.4, 3.5)
    for ax in (a, b): ax.set_yscale('log'); ax.set_ylim(yl); ax.axhline(1, color=GUIDE, lw=0.7, zorder=0); log_ticks(ax.yaxis, [0.5, 0.75, 1, 1.5, 2, 3])
    a.set_xlim(0, 4050); a.set_xticks(range(0, 4001, 500)); a.set_xticklabels([f'{v:,}' if v % 1000 == 0 else '' for v in range(0, 4001, 500)]); pts(a, S.elev_m, S.ratio, ms=4.2)
    for _, q in E.iterrows():
        lo, hi = (float(v) for v in q.band.split('-'))
        if q.n >= 5: a.plot([lo + 25, hi - 25], [q.r_CHIRPS] * 2, color='k', lw=1.7, zorder=5, solid_capstyle='butt')
    a.set_xlabel('Gauge elevation (m a.s.l.)'); a.set_ylabel('CHIRPS/gauge ratio')
    LY = ['r_CHPclim', 'r_CHIRP', 'r_CHIRPS']; b.set_xlim(-0.35, 2.35)
    for lee, st, col, mk, dx in ((False, 'windward', CW, 'o', -0.05), (True, 'trans', CL, 's', 0.05)):
        for _, q in D[LEE == lee].iterrows(): b.plot(range(3), q[LY].astype(float), color=col, lw=0.6, alpha=0.6 if lee else 0.22, zorder=1.5)
        t = T[T.set == st].set_index('layer').loc[LY]; x = np.arange(3) + dx; b.vlines(x, t.lo, t.hi, color='k', lw=1.2, zorder=4); b.plot(x, t['median'], color='k', lw=1.2, zorder=4); b.plot(x, t['median'], ls='', marker=mk, ms=6, mfc=col, mec='k', mew=0.8, zorder=5)
        say('Fig5b', st, t[['median', 'lo', 'hi']].round(2).values.tolist())
    b.set_xticks(range(3)); b.set_xticklabels(['Climatology\n(CHPclim v2)', 'With satellite\n(CHIRP v3)', 'With gauges\n(CHIRPS v3)']); b.tick_params(axis='x', length=0, pad=4); b.set_ylabel('Product/gauge ratio')
    h = gauge_handles() + [Line2D([], [], color='k', lw=1.7, label='Band median (a); median and 95% interval (b)')]
    fig.legend(handles=h, loc='lower center', ncol=3, bbox_to_anchor=(0.5, 0.05 / H), columnspacing=1.8, handlelength=1.6); letter(fig, 'a', 0.1, 8.1); letter(fig, 'b', 9.85, 8.1); save(fig, 'Figure_5')


# ---------------------------------------------------------------- Figure 6
def figure_6():
    H = 10.0; fig = new_fig(H); a = axcm(fig, 1.4, 1.95, 7.2, 7.5); b = axcm(fig, 10.35, 5.75, 6.45, 3.7); c1 = axcm(fig, 10.35, 1.85, 2.95, 2.2); c2 = axcm(fig, 13.85, 1.85, 2.95, 2.2)
    D = pd.read_csv(IN + r'\r34_sat_vs_rnl_undercatch\A5_D1_rnl_vs_sat_by_station.csv'); D = D[D.threshold_mm == 1.0].set_index('station_uid').loc[UID]; assert len(D) == 64
    xl, yl = (0.92, 3.5), (0.28, 2.2); a.set_xscale('log'); a.set_yscale('log'); a.set_xlim(xl); a.set_ylim(yl); a.axvline(1, color='#C4C4C4', lw=0.7, zorder=0); a.axhline(1, color='#C4C4C4', lw=0.7, zorder=0)
    x = np.array(xl); a.plot(x, 1 / x, color='#555555', lw=0.9, zorder=1); pts(a, D.FR_rnl, D.IR_rnl, ms=4.2); log_ticks(a.xaxis, [1, 1.5, 2, 3]); log_ticks(a.yaxis, [0.3, 0.5, 0.7, 1, 1.5, 2])
    ang = -np.degrees(np.arctan((7.5 / np.log(yl[1] / yl[0])) / (7.2 / np.log(xl[1] / xl[0])))); a.text(2.62, 1 / 2.62 * 1.045, 'equal totals', rotation=ang, rotation_mode='anchor', ha='center', va='bottom', color='#444444')
    a.set_xlabel('Wet-day frequency ratio'); a.set_ylabel('Wet-day amount ratio'); fig.legend(handles=gauge_handles(), loc='lower center', bbox_to_anchor=((1.4 + 3.6) / W, 0.05 / H), ncol=2, columnspacing=1.2, handlelength=1.0)
    say(f'Fig6a medians FR {D.FR_rnl.median():.3f}, IR {D.IR_rnl.median():.3f}')
    yb = (0.85, 3.4); b.set_yscale('log'); b.set_ylim(yb); b.set_xlim(-0.55, 1.6); vcm = 3.7 / np.log(yb[1] / yb[0]); ucm = 6.45 / 2.15; b.axhline(1, color=GUIDE, lw=0.7, zorder=0)
    for i, (k, e) in enumerate((('FR_rnl', 1.50), ('FR_sat', 1.34))):
        v = D[k]; box(b, v, i - 0.30, 0.16); o = swarm(np.log(v.values) * vcm, 0.125, 0.75) / ucm; pts(b, i + 0.12 + o, v.values, ms=3.2, mew=0.25); b.text(i - 0.30, np.percentile(v, 95) * 1.05, f'{v.median():.2f}', ha='center', va='bottom', fontweight='bold'); say(f'Fig6b {k}: median {v.median():.4f} (expected {e})')
    log_ticks(b.yaxis, [1, 1.5, 2, 3]); b.set_xticks([0, 1]); b.set_xticklabels(['rnl (ERA5 split)', 'sat (IMERG split)']); b.tick_params(axis='x', length=0, pad=4); b.set_ylabel('Wet-day frequency ratio')
    A = pd.read_csv(IN + r'\r34_sat_vs_rnl_undercatch\A5_amount_matched_pentads_summary.csv').set_index('product')
    for ax, k, xl_, f, lab in ((c1, 'wet', 5.0, '{:.1f}', 'Wet days per\nfive-day period'), (c2, 'maxshare', 0.8, '{:.2f}', 'Share of rain on\nthe wettest day')):
        v = [A.loc['rnl', k + '_obs'], A.loc['rnl', k + '_prod'], A.loc['sat', k + '_prod']]; ax.barh([2, 1, 0], v, height=0.62, color=[C_GAUGE, C_RNL, C_SAT], lw=0); ax.set_xlim(0, xl_ * 1.12); ax.set_ylim(-0.5, 2.5); ax.set_xticks([0, 1, 2, 3, 4, 5] if k == 'wet' else [0, 0.2, 0.4, 0.6, 0.8]); ax.set_yticks([2, 1, 0]); ax.set_yticklabels(['Gauge', 'rnl', 'sat'] if ax is c1 else []); ax.tick_params(axis='y', length=0); ax.set_xlabel(lab)
        for i, q in zip((2, 1, 0), v): ax.text(q + xl_ * 0.02, i, f.format(q), ha='left', va='center')
        say('Fig6c', k, [round(q, 3) for q in v])
    letter(fig, 'a', 0.1, 9.55); letter(fig, 'b', 9.0, 9.55); letter(fig, 'c', 9.0, 4.15); save(fig, 'Figure_6')


# ---------------------------------------------------------------- Figure S1
def figure_s1():
    H = 9.4; fig = new_fig(H); a = axcm(fig, 1.45, 1.25, 7.2, 6.4); s = 6.7; b = axcm(fig, W - 0.25 - s, 1.95, s, s)
    T = pd.read_csv(IN + r'\r25_diagnosis\D2_mse_partition_and_LOYO_correction.csv').set_index('station_uid').loc[UID]; T['lee'] = LEE; T = T.sort_values('frac_residual_timing'); bot = np.zeros(64); assert np.allclose(T[['frac_mean_bias', 'frac_seasonal_cycle', 'frac_residual_timing']].sum(axis=1), 1)
    C = (('frac_mean_bias', '#882255', 'Mean bias'), ('frac_seasonal_cycle', '#44AA99', 'Seasonal cycle'), ('frac_residual_timing', '#D9D9D9', 'Month-to-month error'))
    for k, cc, l in C: a.bar(np.arange(64), T[k], bottom=bot, width=0.86, color=cc, lw=0); bot += T[k].values; say(f'FigS1a {l}: median {T[k].median():.3f}, range {T[k].min():.2f}-{T[k].max():.2f}')
    i = np.where(T.lee)[0]; a.plot(i, np.full(len(i), -0.03), ls='', marker='s', ms=3.6, mfc=CL, mec=EDGE, mew=0.4, clip_on=False); a.set_xlim(-0.8, 63.8); a.set_ylim(0, 1); a.set_xticks([]); a.set_xlabel('64 gauges, sorted by month-to-month error', labelpad=10); a.set_ylabel('Share of monthly mean squared error'); a.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:.1f}'))
    h = [Patch(fc=cc, label=l) for _, cc, l in C] + [Line2D([], [], ls='', marker='s', ms=4.2, mfc=CL, mec=EDGE, mew=0.4, label='Trans-Himalayan gauge')]
    fig.legend(handles=h, loc='lower left', bbox_to_anchor=(1.35 / W, 7.75 / H), ncol=2, borderaxespad=0, borderpad=0, columnspacing=1.2, handlelength=1.1, labelspacing=0.4)
    D = pd.read_csv(IN + r'\r25_diagnosis\D3_cold_vs_monsoon_by_station.csv').set_index('station_uid').loc[UID]; D['short'] = S.short; lim = (0.4, 4.7); b.set_xscale('log'); b.set_yscale('log'); b.set_xlim(lim); b.set_ylim(lim)
    b.plot(lim, lim, color='#777777', lw=0.8, ls=(0, (4, 2)), zorder=1); b.axvline(1, color='#C4C4C4', lw=0.7, zorder=0); b.axhline(1, color='#C4C4C4', lw=0.7, zorder=0); pts(b, D.ratio_JJAS, D.ratio_cold, ms=4.4)
    pos = {'Samar Gaun': (4.6, 2.25, 'right', (0.8, 0)), 'Manang Bhot': (4.6, 1.10, 'right', (0.55, 1)), 'Muktinath': (1.82, 1.60, 'left', None), 'Larke Samdo': (1.45, 2.65, 'center', (0.5, 0)), 'Chhekampar': (0.97, 2.057, 'right', None), 'Chhoser': (0.775, 1.281, 'right', None),
           'Thakmarpha': (1.43, 1.215, 'left'), 'Jomsom': (1.70, 0.78, 'left'), 'Dhakarjhong': (2.07, 0.925, 'left', None), 'Lete': (0.87, 0.50, 'center', (0.5, 1))}
    names(b, D[LEE], 'ratio_JJAS', 'ratio_cold', pos)
    for A in (b.xaxis, b.yaxis): log_ticks(A, [0.5, 1, 2, 3, 4])
    b.set_xlabel('CHIRPS/gauge ratio, Jun–Sep'); b.set_ylabel('CHIRPS/gauge ratio, Nov–Apr'); say(f'FigS1b medians JJAS all {D.ratio_JJAS.median():.3f} W {D.ratio_JJAS[~LEE].median():.3f} T {D.ratio_JJAS[LEE].median():.3f}; cold all {D.ratio_cold.median():.3f} W {D.ratio_cold[~LEE].median():.3f} T {D.ratio_cold[LEE].median():.3f}; n {D.ratio_cold.notna().sum()}; max {D.ratio_JJAS.max():.2f} {D.ratio_cold.max():.2f}'); print(D[LEE][['short', 'ratio_JJAS', 'ratio_cold']].to_string())
    h = gauge_handles(); fig.legend(handles=h, loc='lower center', bbox_to_anchor=((W - 0.25 - s / 2 - 0.5) / W, 0.02), ncol=2, columnspacing=1.0, handlelength=1.0); b.text(3.25, 3.25 * 1.05, '1:1 line', rotation=45, rotation_mode='anchor', ha='center', va='bottom', color='#444444')
    letter(fig, 'a', 0.1, 8.8); letter(fig, 'b', W - 0.25 - s - 1.35, 8.8); save(fig, 'Figure_S1')


# ---------------------------------------------------------------- Figure S2
def figure_s2():
    H = 8.6; fig = new_fig(H); a = axcm(fig, 1.55, 1.95, 7.0, 6.0); b = axcm(fig, 9.75, 1.95, 7.0, 6.0)
    d, _ = elev_panel(a, 'daily_rel_bias_pct', 'Bias of CHIRPS total (%)'); a.axvline(0, color='#B5B5B5', lw=0.8, zorder=0.5); a.set_xscale('function', functions=(lambda v: np.log1p(np.maximum(np.asarray(v, float), -99.9) / 100), lambda u: 100 * np.expm1(u))); a.set_xlim(-63, 330); a.set_xticks([-50, -25, 0, 50, 100, 200, 300]); a.set_xticklabels(['−50', '−25', '0', '50', '100', '200', '300']); a.xaxis.set_minor_locator(NullLocator()); a.set_ylabel('Gauge elevation (m a.s.l.)')
    say(f'FigS2a median bias {d.point.median():.2f}%; range {d.point.min():.1f} to {d.point.max():.1f}; CI {d.p2_5.min():.1f} to {d.p97_5.max():.1f}')
    d, off = elev_panel(b, 'daily_kge', 'Daily KGE', clip_lo=-1.0); b.set_xlim(-1.0, 0.65); b.set_xticks([-1, -0.5, 0, 0.5]); b.set_xticklabels(['−1.0', '−0.5', '0.0', '0.5']); b.set_ylabel('Gauge elevation (m a.s.l.)'); assert off.sum() == 1; q = d[off].iloc[0]; el = S.elev_m[off].iloc[0]
    b.annotate('', xy=(-1.0, el), xytext=(-0.88, el), arrowprops=dict(arrowstyle='-|>,head_width=0.18,head_length=0.36', color=CL, lw=1.2, shrinkA=0, shrinkB=0)); b.text(-0.98, 3752, f'{q["name"]}: {q.point:.2f}'.replace('-', '−'), ha='left', va='center')
    cut = d[(d.p2_5 < -1.0) & ~off]; say(f'FigS2b median KGE {d.point.median():.3f}; off-scale {q["name"]} {q.point:.2f} ({q.p2_5:.2f} to {q.p97_5:.2f}) at {el:.0f} m; intervals cut at -1.0: ' + '; '.join(f'{r["name"]} {r.point:.2f} ({r.p2_5:.2f} to {r.p97_5:.2f})' for _, r in cut.iterrows()))
    letter(fig, 'a', 0.1, 8.1); letter(fig, 'b', 8.3, 8.1); h = gauge_handles() + [Line2D([], [], color='#666666', lw=0.8, label='95% interval'), Line2D([], [], color='#333333', lw=0.8, ls=(0, (4, 2)), label='Median of 64 gauges')]
    fig.legend(handles=h, loc='lower center', ncol=4, bbox_to_anchor=(0.5, 0.05 / H), columnspacing=1.8, handlelength=1.6); save(fig, 'Figure_S2')


# ---------------------------------------------------------------- Figure S3
def figure_s3():
    H = 8.0; fig = new_fig(H); ax = [axcm(fig, 1.3, 2.45, 4.6, 4.9), axcm(fig, 7.35, 2.45, 4.6, 4.9)]; c = axcm(fig, 13.15, 2.45, 3.6, 4.9)
    K = pd.read_csv(SEC + r'\skill_by_period_station.csv'); K['grp'] = (K.tier == 'PROBABLE') & (K.in_used_list_pre2011_sampled > 0); PER = ['P1_1981_1995', 'P2_1996_2010', 'P3_2011_2022']
    CG = {True: ('#882255', 'D', 'Probable match in station lists before 2011 (23)'), False: ('#44AA99', 'o', 'No probable match (26)')}; assert K[K.grp].station_uid.nunique() == 23 and K[~K.grp].station_uid.nunique() == 26 and (K[K.tier == 'PROBABLE'].in_used_list_2011_2024_months == 0).all()
    for A, m, lab, yl in ((ax[0], 'daily_r', 'Daily correlation', (0, 0.62)), (ax[1], 'monthly_anom_r', 'Monthly anomaly correlation', (0, 0.9))):
        A.set_ylim(yl); A.set_xlim(-0.55, 2.55); vcm = 4.9 / yl[1]; ucm = 4.6 / 3.1; A.axvspan(1.5, 2.55, color='#EFEFEF', zorder=0, lw=0)
        for j, grp in enumerate((True, False)):
            col, mk, _ = CG[grp]
            for i, p in enumerate(PER):
                v = K[(K.grp == grp) & (K.period == p)][m].dropna().values; assert v.min() > yl[0] and v.max() < yl[1]; x = i + (j - 0.5) * 0.46; o = swarm(v * vcm, 0.10, 0.26) / ucm
                A.plot(x + o, v, ls='', marker=mk, ms=2.6, mfc=col, mec='none', alpha=0.75, zorder=2); A.plot([x - 0.19, x + 0.19], [np.median(v)] * 2, color='k', lw=1.6, zorder=3, solid_capstyle='butt'); say(f'FigS3 {m} {p} probable={grp}: n {len(v)} median {np.median(v):.3f}')
        A.set_xticks(range(3)); A.set_xticklabels(['1981–\n1995', '1996–\n2010', '2011–\n2022']); A.tick_params(axis='x', length=0, pad=4); A.set_ylabel(lab); A.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:.1f}')); A.set_yticks(np.arange(0, yl[1], 0.1 if yl[1] < .7 else 0.2))
    R = pd.read_csv(SEC + r'\representativeness_2011_2022_vs_1981_2010.csv'); v = R.annual_change_pct.dropna(); assert len(v) == 47; n = c.hist(np.clip(v, -39.9, 39.9), bins=np.arange(-40, 42.5, 5), color='#9A9A9A', ec='white', lw=0.5)[0]; c.axvline(v.median(), color='k', lw=0.9, ls=(0, (4, 2)))
    c.set_ylim(0, 14.5); c.set_yticks(range(0, 13, 2)); c.spines['left'].set_bounds(0, 12); c.text(v.median(), 14.6, f'median {v.median():.1f}%'.replace('-', '−'), ha='center', va='bottom'); c.set_xticks([-40, -20, 0, 20, 40]); c.set_xticklabels(['−40', '−20', '0', '20', '40']); c.set_xlabel('Change in annual total,\n2011–2022 vs 1981–2010 (%)'); c.set_ylabel('Number of gauges'); say(f'FigS3c n {len(v)} median {v.median():.2f}; beyond +/-40%: {[(r["name"], round(r.annual_change_pct, 1)) for _, r in R[R.annual_change_pct.abs() > 40].iterrows()]}; counts {n.astype(int).tolist()}')
    h = [Line2D([], [], ls='', marker=CG[k][1], ms=4, mfc=CG[k][0], mec='none', label=CG[k][2]) for k in (True, False)] + [Line2D([], [], color='k', lw=1.6, label='Group median'), Patch(fc='#E3E3E3', label='Lists hold no probable match after 2010')]
    fig.legend(handles=h, loc='lower left', ncol=2, bbox_to_anchor=(1.1 / W, 0.05 / H), columnspacing=1.6, handlelength=1.4, labelspacing=0.4); letter(fig, 'a', 0.1, 7.5); letter(fig, 'b', 6.15, 7.5); letter(fig, 'c', 12.1, 7.5); save(fig, 'Figure_S3')


for nm_, fn_ in (('Figure_1', figure_1), ('Figure_2', figure_2), ('Figure_3', figure_3), ('Figure_4', figure_4), ('Figure_5', figure_5), ('Figure_6', figure_6), ('Figure_S1', figure_s1), ('Figure_S2', figure_s2), ('Figure_S3', figure_s3)):
    if not ONLY or nm_ in ONLY: fn_()
