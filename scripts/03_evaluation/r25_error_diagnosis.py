# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""R25: exploratory diagnosis of CHIRPS v3 errors (D1-D4 error diagnosis framework, specified before running).
16 IN_BASIN gauges, 2011-2024, containing cell, lag 0, QC mask ALL (as v2 primary). Inputs read-only. Usage: python -I r25_error_diagnosis.py <new_output_folder>"""
import sys, os, json, math
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy.stats import spearmanr
import precip_data as D, eval_lib as L
OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False)
YEARS = np.arange(D.Y0, D.Y1 + 1); NY = len(YEARS); B = 2000; rng = np.random.default_rng(20261215)
W = np.vstack([np.ones(NY)] + [np.bincount(rng.integers(0, NY, NY), minlength=NY) for _ in range(B)])  # row 0 = point estimate
ELEV = {s: float(D.sm.loc[s, 'elevation_m']) for s in D.S16}; NAME = {s: D.sm.loc[s, 'name'] for s in D.S16}
SEAS = {'all': list(range(1, 13)), 'JJAS': [6, 7, 8, 9], 'OctMay': [10, 11, 12, 1, 2, 3, 4, 5], 'cold_NovApr': [11, 12, 1, 2, 3, 4]}
DF = {s: D.build(s, mask='ALL') for s in D.S16}


def pct(a, q): a = a[np.isfinite(a)]; return float(np.percentile(a, q)) if len(a) > 100 else np.nan


# ---------- per-year sufficient statistics ----------
def yearstats(df, months, thr):
    o, p = df.obs.values, df.pr.values; m = np.isin(df.index.month, months); yi = np.searchsorted(YEARS, df.index.year.values)
    S = np.zeros((NY, 11))
    for k in range(NY):
        sel = m & (yi == k); oo, pp = o[sel], p[sel]; wo, wp = oo >= thr, pp >= thr; h = wo & wp
        S[k] = [wo.sum(), wp.sum(), oo[wo].sum(), pp[wp].sum(), oo[~wo].sum(), pp[~wp].sum(), h.sum(), oo[h].sum(), pp[h].sum(), oo.sum(), pp.sum()]
    return S


def d1_components(S):  # S: (..., 11) weighted sums
    No, Np, Wo, Wp, So, Sp, Nh, Ho, Hp, To, Tp = [S[..., i] for i in range(11)]
    with np.errstate(all='ignore'):
        FR = Np / No; IR = (Wp / Np) / (Wo / No); TR = (1 + Sp / Wp) / (1 + So / Wo); R = Tp / To; IRh = Hp / Ho
    return dict(lnR=np.log(R), lnFR=np.log(FR), lnIR=np.log(IR), lnTR=np.log(TR), lnIR_hit=np.log(IRh))


# ---------- D1 ----------
rows1 = []; net1 = []
for thr in (1.0, 2.0):
    for sea, months in SEAS.items():
        if sea == 'cold_NovApr': continue
        per = {}
        for s in D.S16:
            S = yearstats(DF[s], months, thr); comp = d1_components(W @ S); per[s] = comp
            r = dict(threshold_mm=thr, season=sea, station_uid=s, name=NAME[s], elev_m=ELEV[s])
            for k, v in comp.items(): r[k] = float(v[0]); r[k + '_lo'] = pct(v[1:], 2.5); r[k + '_hi'] = pct(v[1:], 97.5)
            chk = comp['lnFR'][0] + comp['lnIR'][0] + comp['lnTR'][0] - comp['lnR'][0]; assert abs(chk) < 1e-9, chk
            rows1.append(r)
        for k in ('lnR', 'lnFR', 'lnIR', 'lnTR', 'lnIR_hit'):
            M = np.nanmedian(np.vstack([per[s][k] for s in D.S16]), axis=0); rho = spearmanr([ELEV[s] for s in D.S16], [per[s][k][0] for s in D.S16]).correlation
            net1.append(dict(threshold_mm=thr, season=sea, component=k, median16=float(M[0]), lo=pct(M[1:], 2.5), hi=pct(M[1:], 97.5), median16_as_ratio=float(np.exp(M[0])), spearman_vs_elev=float(rho)))
T1 = pd.DataFrame(rows1); T1.to_csv(os.path.join(OUT, 'D1_frequency_intensity_by_station.csv'), index=False, mode='x', encoding='utf-8-sig')
N1 = pd.DataFrame(net1); N1.to_csv(os.path.join(OUT, 'D1_network_medians.csv'), index=False, mode='x', encoding='utf-8-sig')

# ---------- D2 ----------
rows2 = []
for s in D.S16:
    df = DF[s]; y, m, o, p = L.monthly_valid_table(df.index.values.astype('datetime64[D]'), df.obs.values, df.pr.values); e = p - o; N = len(e); Bm = e.mean()
    cm = {mm: e[m == mm].mean() for mm in np.unique(m)}; c = np.array([cm[mm] for mm in m])
    mse = np.mean(e ** 2); comp_b = Bm ** 2; comp_s = np.mean((c - Bm) ** 2); comp_r = np.mean((e - c) ** 2); assert abs(mse - comp_b - comp_s - comp_r) < 1e-6 * mse
    pred = {'single_scale': np.full(N, np.nan), 'monthly_scale': np.full(N, np.nan), 'monthly_additive': np.full(N, np.nan)}
    for yy in np.unique(y):
        tr, te = y != yy, y == yy; k = o[tr].sum() / p[tr].sum(); pred['single_scale'][te] = p[te] * k
        for mm in np.unique(m[te]):
            t2 = tr & (m == mm); i2 = te & (m == mm)
            if t2.sum() == 0: continue
            pred['monthly_scale'][i2] = p[i2] * (o[t2].sum() / p[t2].sum() if p[t2].sum() > 0 else 1.0); pred['monthly_additive'][i2] = np.maximum(p[i2] - e[t2].mean(), 0)
    rmse_raw = math.sqrt(mse); r = dict(station_uid=s, name=NAME[s], elev_m=ELEV[s], n_months=N, obs_mean_mm=o.mean(), mean_error_mm=Bm, rmse_raw_mm=rmse_raw, frac_mean_bias=comp_b / mse, frac_seasonal_cycle=comp_s / mse, frac_residual_timing=comp_r / mse)
    for k, v in pred.items(): ok = np.isfinite(v); r['skill_LOYO_' + k] = 1 - math.sqrt(np.mean((v[ok] - o[ok]) ** 2)) / math.sqrt(np.mean((p[ok] - o[ok]) ** 2))
    rows2.append(r)
T2 = pd.DataFrame(rows2); T2.to_csv(os.path.join(OUT, 'D2_mse_partition_and_LOYO_correction.csv'), index=False, mode='x', encoding='utf-8-sig')

# ---------- D3 ----------
HIGH = [s for s in D.S16 if ELEV[s] >= 3000]; LOW = [s for s in D.S16 if ELEV[s] < 1500]
lnR = {}; rows3 = []
for s in D.S16:
    Sc = yearstats(DF[s], SEAS['cold_NovApr'], 1.0); Sj = yearstats(DF[s], SEAS['JJAS'], 1.0)
    Rc = np.log((W @ Sc[:, 10]) / (W @ Sc[:, 9])); Rj = np.log((W @ Sj[:, 10]) / (W @ Sj[:, 9])); Dd = Rc - Rj; lnR[s] = Dd
    rows3.append(dict(station_uid=s, name=NAME[s], elev_m=ELEV[s], group='high' if s in HIGH else ('low' if s in LOW else 'mid'), obs_cold_mm_per_yr=Sc[:, 9].mean(), obs_JJAS_mm_per_yr=Sj[:, 9].mean(), n_years_cold_obs_lt20mm=int((Sc[:, 9] < 20).sum()),
                      ratio_cold=float(np.exp(Rc[0])), ratio_JJAS=float(np.exp(Rj[0])), D=float(Dd[0]), D_lo=pct(Dd[1:], 2.5), D_hi=pct(Dd[1:], 97.5)))
T3 = pd.DataFrame(rows3); T3.to_csv(os.path.join(OUT, 'D3_cold_vs_monsoon_by_station.csv'), index=False, mode='x', encoding='utf-8-sig')
mh = np.nanmedian(np.vstack([lnR[s] for s in HIGH]), 0); ml = np.nanmedian(np.vstack([lnR[s] for s in LOW]), 0); dl = mh - ml
N3 = pd.DataFrame([dict(stat='median_D_high', value=mh[0], lo=pct(mh[1:], 2.5), hi=pct(mh[1:], 97.5)), dict(stat='median_D_low', value=ml[0], lo=pct(ml[1:], 2.5), hi=pct(ml[1:], 97.5)), dict(stat='contrast_high_minus_low', value=dl[0], lo=pct(dl[1:], 2.5), hi=pct(dl[1:], 97.5))])
N3.to_csv(os.path.join(OUT, 'D3_contrast.csv'), index=False, mode='x', encoding='utf-8-sig')

# ---------- D4 ----------
nm = {NAME[s]: s for s in D.S16}; PAIRS = [('Kali Gandaki', 'Tatopani (Ratopani)', 'Dhakarjhong', 'primary'), ('Marsyangdi', 'Sikles', 'Manang Bhot', 'primary'), ('Budhi Gandaki', 'Gharedhunga', 'Larke Samdo', 'primary'), ('Trishuli-Tsum', 'Nuwakot', 'Chhekampar', 'secondary')]


def annual(s):
    y, o, p = L.annual_table(DF[s].index.values.astype('datetime64[D]'), DF[s].obs.values, DF[s].pr.values); A = np.full((NY, 3), 0.0)
    for yy, oo, pp in zip(y, o, p): k = int(np.searchsorted(YEARS, yy)); A[k] = [1, oo, pp]
    return A


rows4 = []; CLIM = D.CUBE[(D.IDX.year >= D.Y0) & (D.IDX.year <= D.Y1)].sum(0) / NY
for valley, w, l, conf in PAIRS:
    Aw, Al = annual(nm[w]), annual(nm[l]); both = (Aw[:, 0] * Al[:, 0])  # same years at both ends
    Wb = W * both[None, :]
    def mean(A, j): return (Wb @ A[:, j]) / Wb.sum(1)
    ro = np.log(mean(Al, 1) / mean(Aw, 1)); rp = np.log(mean(Al, 2) / mean(Aw, 2)); si = rp / ro
    # straight-line CHIRPS profile (2011-2024 mean annual) between the two cells
    (i0, j0), (i1, j1) = D.cell_rc(nm[w]), D.cell_rc(nm[l]); nstep = int(max(abs(i1 - i0), abs(j1 - j0))) + 1; prof = [float(CLIM[int(round(i0 + (i1 - i0) * t)), int(round(j0 + (j1 - j0) * t))]) for t in np.linspace(0, 1, nstep)]
    rows4.append(dict(valley=valley, windward=w, leeward=l, confidence=conf, n_common_years=int(both.sum()), obs_windward_mm=mean(Aw, 1)[0], obs_leeward_mm=mean(Al, 1)[0], chirps_windward_mm=mean(Aw, 2)[0], chirps_leeward_mm=mean(Al, 2)[0],
                      ratio_obs=float(np.exp(ro[0])), ratio_obs_lo=float(np.exp(pct(ro[1:], 2.5))), ratio_obs_hi=float(np.exp(pct(ro[1:], 97.5))), ratio_chirps=float(np.exp(rp[0])), ratio_chirps_lo=float(np.exp(pct(rp[1:], 2.5))), ratio_chirps_hi=float(np.exp(pct(rp[1:], 97.5))),
                      smoothing_index=float(si[0]), smoothing_lo=pct(si[1:], 2.5), smoothing_hi=pct(si[1:], 97.5), chirps_profile_mm=json.dumps([round(v) for v in prof])))
T4 = pd.DataFrame(rows4); T4.to_csv(os.path.join(OUT, 'D4_windward_leeward_pairs.csv'), index=False, mode='x', encoding='utf-8-sig')
json.dump(dict(script='r25_error_diagnosis.py', analysis='D1-D4 error diagnosis', B=B, seed=20261215, stations=D.S16, high=HIGH, low=LOW), open(os.path.join(OUT, 'run_record.json'), 'x'), indent=1)
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 40)
print(N1[N1.threshold_mm == 1.0].round(3).to_string()); print(N1[(N1.threshold_mm == 2.0) & (N1.season == 'all')].round(3).to_string())
print(T1[(T1.threshold_mm == 1.0) & (T1.season == 'all')][['name', 'elev_m', 'lnR', 'lnFR', 'lnIR', 'lnTR', 'lnIR_hit']].round(2).to_string())
print(T2.round(2).to_string()); print(T3.round(2).to_string()); print(N3.round(3).to_string()); print(T4.drop(columns='chirps_profile_mm').round(2).to_string()); print(T4[['valley', 'chirps_profile_mm']].to_string())
