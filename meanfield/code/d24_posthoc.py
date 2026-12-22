#!/usr/bin/env python3
# D24 POST HOC description of the two leads (written 2026-12-22 AFTER the result; changes no threshold or p-value).
import numpy as np
from d24_lib import *
j0, x = load(); n = len(x); y, ok = detrend(x); f = grid(n); t = np.arange(n)
print("D24 POST HOC (after the result) | leads only")
print("1. the 2-day alternation: component of the series that changes sign every day, y(t) * (-1)^t")
alt = y * (-1.0) ** t
for a in range(0, n, 1826):
    seg = slice(a, min(a + 1826, n)); k = ok[seg].sum()
    if k < 300: continue
    m = alt[seg][ok[seg]].mean(); se = y[seg][ok[seg]].std() / np.sqrt(k)
    print("   %s to %s: days %4d | mean of y(-1)^t %+6.2f uT (+- %.2f) | sd of y %.1f" % (jdstr(j0 + a), jdstr(j0 + min(a + 1826, n) - 1), k, m, se, y[seg][ok[seg]].std())) if False else print("   days %5d-%5d from the start (year %.1f-%.1f): values %4d | mean of y(-1)^t %+6.2f uT (+- %.2f) | sd of y %.1f" % (a, min(a + 1826, n) - 1, 1975.37 + a / 365.25, 1975.37 + min(a + 1826, n) / 365.25, k, m, se, y[seg][ok[seg]].std()))
m = alt[ok].mean(); print("   whole record: mean of y(-1)^t %+.2f uT (+- %.2f); as a line of amplitude %.2f uT" % (m, y[ok].std() / np.sqrt(ok.sum()), abs(m)))
d = np.diff(np.flatnonzero(ok)); print("   spacing of successive observed days: 1 day %.1f%%, 2 days %.1f%%, 3 or more %.1f%%" % (100 * np.mean(d == 1), 100 * np.mean(d == 2), 100 * np.mean(d >= 3)))
par = t[ok] % 2; print("   observed days on even / odd day numbers: %d / %d" % ((par == 0).sum(), (par == 1).sum()))
print("2. the rotation lead: z of the real series near 26.87 d, by half of the record")
H = n // 2
for nm, seg in (("first half", y[:H]), ("second half", y[H:])):
    mm = len(seg); fh = grid(mm); z = zspec(seg, mm); sel = (1 / np.maximum(fh, 1e-9) > 26.0) & (1 / np.maximum(fh, 1e-9) < 28.0); j = np.flatnonzero(sel)[np.argmax(z[sel])]
    print("   %s: highest z between 26 and 28 d = %.1f at %.3f d" % (nm, z[j], 1 / fh[j]))
