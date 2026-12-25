# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""Trend / homogeneity helpers (descriptive use only). 
sen_slope: Theil-Sen (scipy.stats.theilslopes, 95 % interval). mk: Mann-Kendall S, tau, Z with tie correction. hamed_rao_factor: variance inflation n/n* from significant rank autocorrelations of Sen-detrended data
(Hamed and Rao 1998). pettitt: change-point statistic, approximate p = 2 exp(-6 U^2 / (n^3 + n^2))."""
import math
import numpy as np
from scipy import stats


def sen_slope(t, y):
    t = np.asarray(t, float); y = np.asarray(y, float); s, ic, lo, hi = stats.theilslopes(y, t, 0.95); return float(s), float(lo), float(hi), float(ic)


def mk(y):
    y = np.asarray(y, float); n = len(y); S = 0
    for i in range(n - 1): S += np.sign(y[i + 1:] - y[i]).sum()
    _, cnt = np.unique(y, return_counts=True); var = (n * (n - 1) * (2 * n + 5) - np.sum(cnt * (cnt - 1) * (2 * cnt + 5))) / 18.0
    z = 0.0 if S == 0 else (S - np.sign(S)) / math.sqrt(var); p = 2 * (1 - stats.norm.cdf(abs(z))); tau = S / (n * (n - 1) / 2)
    return dict(S=float(S), tau=float(tau), Z=float(z), p_two_sided_uncorrected=float(p), var_S=float(var))


def hamed_rao_factor(t, y):
    t = np.asarray(t, float); y = np.asarray(y, float); n = len(y)
    if n < 8: return np.nan
    sl = sen_slope(t, y)[0]; res = y - sl * t; r = stats.rankdata(res); r = r - r.mean(); den = (r * r).sum(); acc = 0.0
    for k in range(1, n - 1):
        rho = (r[:-k] * r[k:]).sum() / den; lo = (-1 - 1.96 * math.sqrt(n - k - 1)) / (n - k); hi = (-1 + 1.96 * math.sqrt(n - k - 1)) / (n - k)
        if rho < lo or rho > hi: acc += (n - k) * (n - k - 1) * (n - k - 2) * rho
    return 1 + 2.0 / (n * (n - 1) * (n - 2)) * acc


def pettitt(y):
    y = np.asarray(y, float); n = len(y); r = stats.rankdata(y); U = np.array([2 * r[:k + 1].sum() - (k + 1) * (n + 1) for k in range(n)]); k = int(np.argmax(np.abs(U))); K = abs(U[k])
    return dict(change_index_last_of_first_segment=k, K=float(K), p_approx=float(min(1.0, 2 * math.exp(-6 * K ** 2 / (n ** 3 + n ** 2)))))


def lag1_autocorr(x):
    x = np.asarray(x, float); x = x - x.mean(); d = (x * x).sum(); return float((x[:-1] * x[1:]).sum() / d) if d > 0 else np.nan
