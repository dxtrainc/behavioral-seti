#!/usr/bin/env python3
"""POST-HOC (user request 2026-10-06; reporting only). Is the Test 10/11 p-mode-band noise seasonal / elevation-driven?
On the registered prep (prep_2019.npz, Ypm = 1-h running mean removed, standardised ONCE per channel over the year, so daily
levels survive): per observing day and antenna/pol, a key-like zero-sum differential (mean of the upper half of the used
channels minus the lower half), boxcar-smoothed to 5 min (bits of ~10-40 min), its robust variance. Against the Sun's
elevation at Owens Valley (37.2332 N, 118.2861 W) over that day's minutes. Then the sensitivity an inverse-variance-in-time
weighting would give vs the registered equal weighting.
Usage: pm_noise_elev.py PREP.npz"""
import sys, numpy as np
Z = np.load(sys.argv[1]); t = Z["t"]; day = Z["day"]; used = Z["used"]; Y = Z["Ypm"]          # (T, A, 2, C) float32
T, A, P2, C = Y.shape; print(f"POST-HOC p-mode-band noise vs solar elevation; {T} minutes, {day.max()+1} observing days", flush=True)
def sun_elev(tday):                       # t = days since 2010-01-01 UTC; NOAA-style low-precision solar position
    jd = tday + 2455197.5; n = jd - 2451545.0; L = np.radians((280.46 + 0.9856474 * n) % 360); g = np.radians((357.528 + 0.9856003 * n) % 360)
    lam = L + np.radians(1.915) * np.sin(g) + np.radians(0.020) * np.sin(2 * g); eps = np.radians(23.439 - 4e-7 * n)
    ra = np.arctan2(np.cos(eps) * np.sin(lam), np.cos(lam)); dec = np.arcsin(np.sin(eps) * np.sin(lam))
    gmst = np.radians((280.46061837 + 360.98564736629 * n) % 360); lst = gmst + np.radians(-118.2861); ha = lst - ra; la = np.radians(37.2332)
    return np.degrees(np.arcsin(np.sin(la) * np.sin(dec) + np.cos(la) * np.cos(dec) * np.cos(ha)))
el = sun_elev(t)
def box5(x):                              # 5-minute boxcar along time on contiguous 60-s bins, NaN-aware
    w = np.isfinite(x); z = np.where(w, x, 0.0); k = np.ones(5); n = np.convolve(w, k, "same"); s = np.convolve(z, k, "same")
    return np.where(n >= 3, s / np.maximum(n, 1), np.nan)
ND = day.max() + 1; V = np.full((ND, A, P2), np.nan); EL = np.zeros(ND); NM = np.zeros(ND); DATE = np.zeros(ND)
for d in range(ND):
    s = day == d; EL[d] = np.median(el[s]); NM[d] = s.sum(); DATE[d] = np.median(t[s])
for a in range(A):
    for p in range(P2):
        u = np.flatnonzero(used[a, p])
        if len(u) < 20: continue
        h = len(u) // 2; Ya = Y[:, a, p, :]
        D = np.nanmean(Ya[:, u[h:]], 1) - np.nanmean(Ya[:, u[:h]], 1)
        for d in range(ND):
            s = np.flatnonzero(day == d); x = box5(D[s]); x = x[np.isfinite(x)]
            if len(x) >= 60: V[d, a, p] = (1.4826 * np.median(np.abs(x - np.median(x)))) ** 2
v = np.nanmedian(V.reshape(ND, -1), 1)                     # per-day noise variance (median over antenna/pol)
ok = np.isfinite(v)
from scipy.stats import spearmanr
r, pr = spearmanr(EL[ok], np.log(v[ok])); print(f"Spearman(daily median solar elevation, log noise variance) = {r:+.2f} (p {pr:.1e}), {ok.sum()} days")
mon = (np.datetime64("2010-01-01") + (DATE * 86400).astype("timedelta64[s]")).astype("datetime64[M]")
print("month    days  median elev (deg)  median noise var (rel. to year median)")
vm = np.nanmedian(v[ok])
for m in np.unique(mon):
    s = (mon == m) & ok; print(f"  {str(m)}  {s.sum():4d}  {np.median(EL[s]):6.1f}             {np.median(v[s])/vm:6.2f}")
for lo, hi in ((0, 25), (25, 35), (35, 45), (45, 55), (55, 90)):
    s = ok & (EL >= lo) & (EL < hi)
    if s.sum(): print(f"  elevation {lo:2d}-{hi:2d} deg: {s.sum():3d} days, median noise var {np.median(v[s])/vm:.2f}")
# sensitivity: signal-to-noise^2 of a coherent signal summed over days, equal weights vs inverse variance per day
n, w = NM[ok], v[ok]
snr2_eq = n.sum() ** 2 / np.sum(n * w); snr2_iv = np.sum(n / w)
q2 = ok & (DATE >= (np.datetime64("2019-04-01") - np.datetime64("2010-01-01")).astype(int)) & (DATE < (np.datetime64("2019-07-01") - np.datetime64("2010-01-01")).astype(int))
snr2_q2 = NM[q2].sum() ** 2 / np.sum(NM[q2] * v[q2])
print(f"amplitude SNR, relative to Q2 with equal weights: full year equal weights {np.sqrt(snr2_eq/snr2_q2):.2f}x; full year inverse-variance-per-day {np.sqrt(snr2_iv/snr2_q2):.2f}x")
print("(a Gaussian-noise estimate; the fold's Gamma/decoy statistic is not modelled, and a heavy-tailed day can matter more than its variance)")
