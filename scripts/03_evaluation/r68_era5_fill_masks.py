# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""R68: were CHIRP v3 inputs filled with ERA5 at the 64 gauge cells in 2011-2022? Reads CHC annual fill masks (downloaded unchanged; sha256 logged).
Usage: python -I r29_run_expanded.py r68_era5_fill_masks.py <new_output_folder>"""
import sys, os, hashlib, urllib.request, csv
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from PIL import Image
from concurrent.futures import ThreadPoolExecutor
import precip_data as D
Image.MAX_IMAGE_PIXELS = None
OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False); RAW = os.path.join(D.P, '01_Raw_Data', '06_Public_Acquired', 'CHIRPS_v3_era5_fillmasks_annual'); os.makedirs(RAW, exist_ok=True)
B = 'https://data.chc.ucsb.edu/products/CHIRPS/v3.0/diagnostics/fillmaps/annual/'
def get(y):
    f = os.path.join(RAW, f'era5-fill.mask.{y}.tif')
    if not os.path.exists(f):
        b = urllib.request.urlopen(urllib.request.Request(B + os.path.basename(f), headers={'User-Agent': 'Mozilla/5.0'}), timeout=90).read(); open(f, 'xb').write(b)
    return y, f, hashlib.sha256(open(f, 'rb').read()).hexdigest()
with ThreadPoolExecutor(4) as ex: F = list(ex.map(get, range(D.Y0, D.Y1 + 1)))
rows = []
for y, f, h in F:
    im = Image.open(f); sc, tp = im.tag_v2.get(33550), im.tag_v2.get(33922); a = np.array(im)
    if y == D.Y0: print('size', a.shape, a.dtype, 'scale', sc, 'tiepoint', tp, 'values', np.unique(a)[:8])
    v = [float(a[int((tp[4] - D.sm.loc[s, 'lat']) / sc[1]), int((D.sm.loc[s, 'lon'] - tp[3]) / sc[0])]) for s in D.S16]
    r0, r1, c0, c1 = int((tp[4] - 29.4) / sc[1]), int((tp[4] - 27.3) / sc[1]), int((82.8 - tp[3]) / sc[0]), int((85.8 - tp[3]) / sc[0]); w = a[r0:r1, c0:c1]
    rows.append(dict(year=y, gauges_nonzero=int(np.sum(np.array(v) != 0)), gauge_values=sorted(set(v)), box_nonzero_cells=int((w != 0).sum()), box_cells=w.size, global_nonzero_share=float((a > 0).mean()), sha256=h, source=B + os.path.basename(f)))
T = pd.DataFrame(rows); T.to_csv(os.path.join(OUT, 'fill_mask_summary.csv'), index=False); print(T.drop(columns=['sha256', 'source']).to_string())