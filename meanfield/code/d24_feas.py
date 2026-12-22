#!/usr/bin/env python3
# D24 FEASIBILITY AND POWER, on surrogates only. From the real series only order-free numbers are printed (coverage,
# spread). The periodogram of the real series is NOT computed here.
import numpy as np
from d24_lib import *
j0, x = load(); n = len(x); y, ok = detrend(x); f = grid(n); FAM = families(f, n)
print("D24 FEASIBILITY | WSO daily mean field | first day JD %d | span %d days = %.1f yr | days with a value %d (%.1f%%) | sd %.1f uT, median |B| %.1f uT, sd after removing the 365-day running mean %.1f uT"
      % (j0, n, n / YEAR, ok.sum(), 100 * ok.mean(), np.nanstd(x), np.nanmedian(np.abs(x)), y[ok].std()))
yr = (np.arange(n) / YEAR).astype(int); cov = np.array([ok[yr == k].mean() for k in range(yr.max() + 1)])
print("   coverage per year of record: min %.2f, median %.2f | frequencies per family: %s | resolution 1/%.1f yr" % (cov.min(), np.median(cov), {k: int(v.sum()) for k, v in FAM.items()}, n / YEAR))
def nullmax(seed, count):
    rng = np.random.default_rng(seed); out = {k: [] for k in FAM}
    for _ in range(count):
        z = zspec(y * surrogate(y, rng), n)
        for k, m in FAM.items(): out[k].append(z[m].max())
    return {k: np.array(v) for k, v in out.items()}
A = nullmax([24, 2], 1000); thr = {k: np.sort(v)[-10] for k, v in A.items()}
print("1%% family thresholds (power over local mean level; 10th largest of 1,000 surrogates): %s | median of surrogate maxima: %s"
      % (", ".join("%s %.1f" % kv for kv in thr.items()), ", ".join("%s %.1f" % (k, np.median(v)) for k, v in A.items())))
B = nullmax([24, 3], 1000)
print("check on 1,000 further surrogates, fraction above threshold: " + ", ".join("%s %.3f" % (k, np.mean(B[k] > thr[k])) for k in FAM))
rng = np.random.default_rng([24, 4]); t = np.arange(n); m = FAM["candidate"]; fi = np.flatnonzero(m)
print("injection of a strictly periodic sinusoid into surrogates (random candidate frequency, random phase; added on observed days before detrending), 100 draws per amplitude; recovered = candidate maximum above threshold within 2 bins of the injected frequency")
for band in ((2.1, 8), (10.34, 24), (31, 120)):
    sel = fi[(1 / f[fi] >= band[0]) & (1 / f[fi] <= band[1])]
    for amp in (1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0):
        hit = 0
        for _ in range(100):
            j = rng.choice(sel); xi = x + amp * np.sin(2 * np.pi * f[j] * t + rng.uniform(0, 2 * np.pi)); yi, _ = detrend(xi)
            # the surrogate signs are applied to the natural part only: the injected line must stay coherent
            yn = y * surrogate(y, rng) + (yi - y)
            z = zspec(yn, n); zz = np.where(m, z, -1); jj = int(np.argmax(zz)); hit += (zz[jj] > thr["candidate"]) and abs(jj - j) <= 2
        print("   periods %5.1f-%5.1f d  amplitude %.2f uT: recovered %3.0f%%" % (band[0], band[1], amp, 100 * hit / 100))
