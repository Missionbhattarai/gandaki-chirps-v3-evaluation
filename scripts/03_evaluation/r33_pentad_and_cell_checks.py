# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""Post-hoc sensitivity checks (definitions fixed before running): P2 point-vs-area, P1 pentad scale, P3 break-flag
sensitivity. Run via r29 (expanded network, 2011-2022). Usage: python -I r29_run_expanded.py r33_pentad_and_cell_checks.py <new_output_folder>"""
import sys, os, json
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy.stats import spearmanr
import precip_data as D, eval_lib as L
OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False)
YEARS = np.arange(D.Y0, D.Y1 + 1); NY = len(YEARS); B = 2000; rng = np.random.default_rng(20261221)
W = np.vstack([np.ones(NY)] + [np.bincount(rng.integers(0, NY, NY), minlength=NY) for _ in range(B)])
ST = D.S16; LEE = {s for s in ST if D.sm.loc[s, 'district'] in ('Mustang', 'Manang') or D.sm.loc[s, 'index_raw'] in ('806', '833')}
BREAK = {'811', '813', '829', '627'}   # Malepatan, Bhadaure Deurali, Sallyan (Kaski), Kuhun (Sundarijal is not in the primary set)
pct = lambda v, q: float(np.percentile(v[np.isfinite(v)], q))


def annual(df):
    y, o, p = L.annual_table(df.index.values.astype('datetime64[D]'), df.obs.values, df.pr.values); M = np.zeros((NY, 3))
    for yy, oo, pp in zip(y, o, p): M[int(np.searchsorted(YEARS, yy))] = [1, oo, pp]
    return M


def slope_ci(As):
    Wm = np.stack([W * a[:, 0][None, :] for a in As], 2); O = np.stack([a[:, 1] for a in As], 1); C = np.stack([a[:, 2] for a in As], 1); den = Wm.sum(1)
    lo, lc = np.log(np.einsum('byn,yn->bn', Wm, O) / den), np.log(np.einsum('byn,yn->bn', Wm, C) / den)
    x = lo - lo.mean(1, keepdims=True); y = lc - lc.mean(1, keepdims=True); b = (x * y).sum(1) / (x * x).sum(1)
    return float(b[0]), pct(b[1:], 2.5), pct(b[1:], 97.5), np.exp(lc[0] - lo[0])


# ---------------- P2 point vs area
base = {s: D.build(s, mask='ALL') for s in ST}
A0 = {s: annual(base[s]) for s in ST}
variants = {'containing_cell': A0, 'mean3x3': {s: annual(D.build(s, mask='ALL', mode='mean3')) for s in ST}, 'bilinear': {s: annual(D.build(s, mask='ALL', mode='bilinear')) for s in ST}}
best, mins, brow = {}, {}, []
for s in ST:
    cand = []
    for di in (-1, 0, 1):
        for dj in (-1, 0, 1):
            df = D.build(s, mask='ALL', di=di, dj=dj)
            if df is None: continue
            a = annual(df); m = a[:, 0] > 0; cand.append((abs(np.log(a[m, 2].mean() / a[m, 1].mean())), a[m, 2].mean() / a[m, 1].mean(), di, dj, a))
    cand.sort(key=lambda t: t[0]); best[s] = cand[0][4]; mins[s] = min(c[1] for c in cand)
    brow.append(dict(station_uid=s, name=D.sm.loc[s, 'name'], leeward=s in LEE, ratio_containing=float(np.exp(np.log(A0[s][A0[s][:, 0] > 0, 2].mean() / A0[s][A0[s][:, 0] > 0, 1].mean()))),
                     ratio_best_cell=cand[0][1], best_di=cand[0][2], best_dj=cand[0][3], ratio_min_3x3=mins[s], gauge_minus_cell_mean_elev_m=D.rep.loc[s, 'station_minus_cell_mean_elev_m']))
variants['best_case_cell_bound'] = best
rows = []
for k, A in variants.items():
    for setname, ss in (('all_64', ST), ('windward_only', [s for s in ST if s not in LEE])):
        b, lo, hi, _ = slope_ci([A[s] for s in ss]); rows.append(dict(product_sampling=k, station_set=setname, n=len(ss), slope=b, ci_lo=lo, ci_hi=hi))
P2 = pd.DataFrame(rows); P2.to_csv(os.path.join(OUT, 'P2_slope_by_sampling.csv'), index=False, mode='x', encoding='utf-8-sig')
BR = pd.DataFrame(brow); BR.to_csv(os.path.join(OUT, 'P2_station_cell_choice.csv'), index=False, mode='x', encoding='utf-8-sig')
lee = BR[BR.leeward]; rho = spearmanr(lee.gauge_minus_cell_mean_elev_m, np.log(lee.ratio_containing)).correlation
P2b = pd.DataFrame([dict(stat='leeward_n', value=len(lee)), dict(stat='leeward_median_ratio_containing', value=lee.ratio_containing.median()), dict(stat='leeward_median_ratio_min_3x3', value=lee.ratio_min_3x3.median()),
                    dict(stat='leeward_n_min3x3_ratio_gt1', value=int((lee.ratio_min_3x3 > 1).sum())), dict(stat='leeward_spearman_ratio_vs_gauge_minus_cell_elev', value=rho),
                    dict(stat='all_spearman_ratio_vs_gauge_minus_cell_elev', value=spearmanr(BR.gauge_minus_cell_mean_elev_m, np.log(BR.ratio_containing)).correlation)])
P2b.to_csv(os.path.join(OUT, 'P2_leeward_bounds.csv'), index=False, mode='x', encoding='utf-8-sig')

# ---------------- P1 pentad scale
def pentad_id(ix):
    d = ix.day; k = np.minimum((d - 1) // 5, 5); return ix.year * 100 + ix.month, k


prow, mrow = [], []
for s in ST:
    df = base[s].copy(); ym, k = pentad_id(df.index); df['pid'] = ym * 10 + k
    full = D.product_series(s); full = full[(full.index.year >= D.Y0) & (full.index.year <= D.Y1)]; fy, fk = pentad_id(full.index); plen = pd.Series(1, index=full.index).groupby(fy * 10 + fk).size()
    g = df.groupby('pid'); n = g.size(); po = g.obs.sum() * plen.reindex(n.index) / n; pp = full.groupby(fy * 10 + fk).sum().reindex(n.index); ok = n >= 4
    po, pp = po[ok], pp[ok]
    mon = df.groupby(df.index.to_period('M'));
    prow.append(dict(station_uid=s, name=D.sm.loc[s, 'name'], leeward=s in LEE, daily_r=L.pearson(df.obs, df.pr), pentad_r=L.pearson(po, pp), pentad_bias_pct=L.rel_bias(po, pp), n_pentads=int(ok.sum())))
    # amount-matched pentads: only pentads with all days valid (exact within-pentad comparison)
    comp = n[n == plen.reindex(n.index)].index
    for pid in comp:
        d = df[df.pid == pid]; to, tp = d.obs.sum(), d.pr.sum()
        if to >= 5 and tp >= 5 and 0.8 <= tp / to <= 1.25:
            mrow.append(dict(station_uid=s, leeward=s in LEE, wet_days_obs=int((d.obs >= 1).sum()), wet_days_chirps=int((d.pr >= 1).sum()), maxshare_obs=d.obs.max() / to, maxshare_chirps=d.pr.max() / tp))
PR = pd.DataFrame(prow); PR.to_csv(os.path.join(OUT, 'P1_pentad_vs_daily_by_station.csv'), index=False, mode='x', encoding='utf-8-sig')
MR = pd.DataFrame(mrow); ms = MR.groupby('station_uid').mean(numeric_only=True)
P1 = pd.DataFrame([dict(stat='median_daily_r', value=PR.daily_r.median()), dict(stat='median_pentad_r', value=PR.pentad_r.median()), dict(stat='median_pentad_bias_pct', value=PR.pentad_bias_pct.median()),
                   dict(stat='n_amount_matched_pentads', value=len(MR)), dict(stat='n_stations_with_matched', value=len(ms)),
                   dict(stat='station_median_wet_days_per_pentad_obs', value=ms.wet_days_obs.median()), dict(stat='station_median_wet_days_per_pentad_chirps', value=ms.wet_days_chirps.median()),
                   dict(stat='n_stations_chirps_more_wet_days', value=int((ms.wet_days_chirps > ms.wet_days_obs).sum())),
                   dict(stat='station_median_maxday_share_obs', value=ms.maxshare_obs.median()), dict(stat='station_median_maxday_share_chirps', value=ms.maxshare_chirps.median()),
                   dict(stat='n_stations_chirps_lower_maxshare', value=int((ms.maxshare_chirps < ms.maxshare_obs).sum()))])
P1.to_csv(os.path.join(OUT, 'P1_pentad_summary.csv'), index=False, mode='x', encoding='utf-8-sig')

# ---------------- P3 break-flag sensitivity
keep = [s for s in ST if D.sm.loc[s, 'index_raw'] not in BREAK]
core = []
for setname, ss in (('all_64', ST), ('excl_break_flagged', keep)):
    m = []
    for s in ss:
        df = base[s]; y, mo, o, p = L.monthly_valid_table(df.index.values.astype('datetime64[D]'), df.obs.values, df.pr.values)
        m.append((L.pearson(df.obs, df.pr), L.rel_bias(df.obs, df.pr), L.anomaly_r(y, mo, o, p)))
    m = np.array(m); b, lo, hi, _ = slope_ci([A0[s] for s in ss])
    core.append(dict(station_set=setname, n=len(ss), median_daily_r=np.median(m[:, 0]), median_bias_pct=np.median(m[:, 1]), median_monthly_anom_r=np.median(m[:, 2]), slope=b, slope_lo=lo, slope_hi=hi))
P3 = pd.DataFrame(core); P3.to_csv(os.path.join(OUT, 'P3_break_flag_sensitivity.csv'), index=False, mode='x', encoding='utf-8-sig')
json.dump(dict(script='r33_pentad_and_cell_checks.py', status='post-hoc sensitivity check (pentad, cell, break)', B=B, seed=20261221, break_excluded=sorted(BREAK)), open(os.path.join(OUT, 'run_record.json'), 'x'), indent=1)
pd.set_option('display.width', 250)
print(P2.round(3).to_string()); print(P2b.round(3).to_string()); print(BR[BR.leeward].round(2).to_string()); print(P1.round(3).to_string()); print(PR.groupby('leeward')[['daily_r', 'pentad_r', 'pentad_bias_pct']].median().round(3)); print(P3.round(3).to_string())
