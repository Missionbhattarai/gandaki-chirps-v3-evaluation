# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""R56 (post hoc, 2026-12-25; added after the main results): is the trans-Himalayan excess a height effect or a setting effect?
Definitions fixed here before the run. Input: r30 station means (64 primary gauges, 2011-2022, containing cell). ratio = CHIRPS / gauge mean annual total.
 (1) Windward gauges only: Spearman rank correlation of ratio with gauge elevation; 95% percentile interval from resampling gauges (n=10000, seed 20261225);
     median ratio of windward gauges below 1500 m, 1500 m and above, 2000 m and above.
 (2) Regrouping of borderline gauges: trans-Himalayan median (median of log ratios, as in the main analysis) for all ten; without Lete (wet gorge);
     Mustang and Manang only (without Larke Samdo and Chhekampar); without all three; and the windward median with Lete moved to it.
No significance test across settings: neighbouring gauges are not independent. Usage: python -I r56_height_vs_setting_check.py <expanded_eval_dir> <out_dir>"""
import sys, os, json, hashlib, numpy as np, pandas as pd
from scipy.stats import spearmanr
src, out = sys.argv[1], sys.argv[2]; os.makedirs(out, exist_ok=False)
f = os.path.join(src, 'r30_gradient', 'station_mean_annual_obs_vs_chirps.csv'); d = pd.read_csv(f); d = d[d.in_primary].copy()
ec = [c for c in d.columns if 'elev' in c.lower()][0]; lee = d.setting.str.startswith('trans'); assert len(d) == 64 and lee.sum() == 10
med = lambda x: float(np.exp(np.median(np.log(x)))); rng = np.random.default_rng(20261225); R = []
def ci(x): b = [med(x[rng.integers(0, len(x), len(x))]) for _ in range(10000)]; return np.percentile(b, [2.5, 97.5])
def add(k, x): x = np.asarray(x, float); lo, hi = ci(x); R.append(dict(check=k, n=len(x), value=med(x), lo=lo, hi=hi))
w = d[~lee]; r, e = w.ratio.to_numpy(), w[ec].to_numpy(); b = []
for _ in range(10000): i = rng.integers(0, len(r), len(r)); b.append(spearmanr(e[i], r[i])[0])
R.append(dict(check='windward: Spearman ratio vs elevation', n=len(r), value=spearmanr(e, r)[0], lo=np.percentile(b, 2.5), hi=np.percentile(b, 97.5)))
add('windward < 1500 m: median ratio', r[e < 1500]); add('windward >= 1500 m: median ratio', r[e >= 1500]); add('windward >= 2000 m: median ratio', r[e >= 2000])
t = d[lee]; nm = t.name.str.lower(); L, S, C = nm.str.contains('lete'), nm.str.contains('larke|samdo'), nm.str.contains('chhekampar'); assert L.sum() == S.sum() == C.sum() == 1, t.name.tolist()
add('trans-Himalayan, all ten', t.ratio); add('without Lete', t.ratio[~L]); add('Mustang and Manang only', t.ratio[~(S | C)]); add('without Lete, Larke Samdo, Chhekampar', t.ratio[~(L | S | C)])
add('windward plus Lete', np.r_[r, t.ratio[L]])
q = pd.DataFrame(R); q.to_csv(os.path.join(out, 'height_vs_setting.csv'), index=False); print(q.round(3).to_string()); print('windward max elevations', sorted(e)[-5:], '| trans', sorted(t[ec]))
json.dump(dict(script='r56', seed=20261225, input=f, input_sha256=hashlib.sha256(open(f, 'rb').read()).hexdigest(), numpy=np.__version__), open(os.path.join(out, 'run_record.json'), 'w'), indent=1)
