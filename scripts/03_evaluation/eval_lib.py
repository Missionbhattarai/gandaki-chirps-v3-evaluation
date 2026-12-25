# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""Shared, unit-tested metric library for the product evaluation (used by r10, tested by r11).
CONVENTIONS (documented, verified in r11):
* Pairs are (obs o, product p) on matched valid dates; relative bias = 100*(mean(p)-mean(o))/mean(o) (undefined if mean(o)<=0).
* KGE (Gupta et al. 2009) = 1 - sqrt((r-1)^2 + (alpha-1)^2 + (beta-1)^2); r = Pearson; alpha = sd(p)/sd(o) (population sd, ddof=0 for both); beta = mean(p)/mean(o).
* Contingency table at threshold thr: event if value >= thr (INCLUSIVE) in both series; a = hits (o event, p event), b = false alarms (p event only), c = misses (o event only), d = correct negatives.
  POD = a/(a+c); FAR = b/(a+b); CSI = a/(a+b+c); FBI = (a+b)/(a+c); HSS = 2(ad-bc)/[(a+c)(c+d)+(a+b)(b+d)]; F = b/(b+d);
  SEDI = [ln F - ln H - ln(1-F) + ln(1-H)] / [ln F + ln H + ln(1-F) + ln(1-H)] with H = POD (Ferro and Stephenson 2011); undefined when H or F is 0 or 1.
* Monthly table: calendar months with >= 90 % of days valid in the PAIRED series; sums are over the matched valid days only.
* Monthly anomaly: for each series separately, anomaly = monthly total - mean of that series over the INCLUDED months of the same calendar month at the same station (in-sample baseline,
  2011-2024 inclusion-masked); variant 'loyo' uses the mean over included months of the same calendar month in OTHER years. r_anom = Pearson(anom_o, anom_p). Months excluded for missing data are excluded from both series and from the baselines.
* Annual: calendar years with >= 90 % valid days; compares matched-day sums.
"""
import math
import numpy as np


def pearson(o, p):
    o = np.asarray(o, float); p = np.asarray(p, float)
    if len(o) < 3 or o.std() == 0 or p.std() == 0: return np.nan
    return float(np.corrcoef(o, p)[0, 1])


def kge_parts(o, p):
    o = np.asarray(o, float); p = np.asarray(p, float)
    r = pearson(o, p); a = p.std() / o.std() if o.std() > 0 else np.nan; b = p.mean() / o.mean() if o.mean() > 0 else np.nan
    k = 1 - math.sqrt((r - 1) ** 2 + (a - 1) ** 2 + (b - 1) ** 2) if all(np.isfinite([r, a, b])) else np.nan
    return dict(r=r, alpha=a, beta=b, kge=k)


def rel_bias(o, p):
    o = np.asarray(o, float); p = np.asarray(p, float)
    return 100 * (p.mean() - o.mean()) / o.mean() if len(o) and o.mean() > 0 else np.nan


def contingency(o, p, thr):
    o = np.asarray(o); p = np.asarray(p); eo = o >= thr; ep = p >= thr
    return int((eo & ep).sum()), int((~eo & ep).sum()), int((eo & ~ep).sum()), int((~eo & ~ep).sum())


def cat_scores(a, b, c, d):
    n = a + b + c + d; nan = float('nan')
    pod = a / (a + c) if a + c else nan; far = b / (a + b) if a + b else nan; csi = a / (a + b + c) if a + b + c else nan; fbi = (a + b) / (a + c) if a + c else nan
    den = (a + c) * (c + d) + (a + b) * (b + d); hss = 2 * (a * d - b * c) / den if den else nan
    H = pod; F = b / (b + d) if b + d else nan
    if np.isfinite(H) and np.isfinite(F) and 0 < H < 1 and 0 < F < 1:
        sedi = (math.log(F) - math.log(H) - math.log(1 - F) + math.log(1 - H)) / (math.log(F) + math.log(H) + math.log(1 - F) + math.log(1 - H))
    else: sedi = nan
    return dict(a=a, b=b, c=c, d=d, POD=pod, FAR=far, CSI=csi, FBI=fbi, HSS=hss, SEDI=sedi)


def monthly_valid_table(dates, o, p, min_frac=0.9):
    """dates: numpy datetime64[D] array; returns arrays year, month, o_sum, p_sum for months with >= min_frac valid days (paired)."""
    import pandas as pd
    df = pd.DataFrame({'y': pd.DatetimeIndex(dates).year, 'm': pd.DatetimeIndex(dates).month, 'o': o, 'p': p})
    g = df.groupby(['y', 'm']).agg(n=('o', 'size'), o=('o', 'sum'), p=('p', 'sum')).reset_index()
    dim = np.array([pd.Period(year=int(y), month=int(m), freq='M').days_in_month for y, m in zip(g.y, g.m)])
    g = g[g.n.values >= min_frac * dim]
    return g.y.values.astype(int), g.m.values.astype(int), g.o.values.astype(float), g.p.values.astype(float)


def anomalies(y, m, x, mode='in_sample'):
    x = np.asarray(x, float); out = np.empty_like(x)
    for mm in range(1, 13):
        s = m == mm
        if not s.any(): continue
        if mode == 'in_sample': out[s] = x[s] - x[s].mean()
        else:
            idx = np.nonzero(s)[0]
            for i in idx:
                oth = [j for j in idx if y[j] != y[i]]
                out[i] = x[i] - (x[oth].mean() if oth else x[idx].mean())
    return out


def anomaly_r(y, m, o, p, mode='in_sample'):
    return pearson(anomalies(y, m, o, mode), anomalies(y, m, p, mode))


def annual_table(dates, o, p, min_frac=0.9):
    import pandas as pd
    di = pd.DatetimeIndex(dates); df = pd.DataFrame({'y': di.year, 'o': o, 'p': p}); g = df.groupby('y').agg(n=('o', 'size'), o=('o', 'sum'), p=('p', 'sum')).reset_index()
    need = np.array([min_frac * (366 if (y % 4 == 0) else 365) for y in g.y]); g = g[g.n.values >= need]
    return g.y.values.astype(int), g.o.values.astype(float), g.p.values.astype(float)


def stationary_bootstrap_index(n, mean_block, rng):
    """Politis-Romano stationary bootstrap indices (circular), mean block length mean_block."""
    q = 1.0 / mean_block; idx = np.empty(n, int); i = 0; cur = rng.integers(n)
    while i < n:
        idx[i] = cur; i += 1
        cur = rng.integers(n) if rng.random() < q else (cur + 1) % n
    return idx
