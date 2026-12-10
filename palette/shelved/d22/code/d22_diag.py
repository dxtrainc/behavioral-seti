#!/usr/bin/env python3
"""D22 diagnostic of the floor (before registration). Catalogue-wide quantities and pairs of stars more than 300 ly apart
only; no statistic of a spatial group's brightness values.
D1: per-star mean of the clipped standardised residual x (a skewed x has a non-zero mean, which alone gives a floor).
D2: the floor of F2 again with x centred on its mean, and out to long time differences.
D3: all-sky common mode: mean of x of all stars measured in the same time bin, by magnitude band."""
import os, sys, numpy as np
H = os.path.expanduser; L = []
def out(*a):
    L.append(" ".join(str(x) for x in a)); print(L[-1], flush=True)
Z = np.load(H("~/d20/geom/K/prep.npz"), allow_pickle=True); NS = len(Z["sid"])
C = np.load(H("~/d22/ep_K.npz")); star, t, f = C["star"], C["t"], C["f"].astype("f8")
ok = np.isfinite(t) & (f > 0); star, t, f = star[ok], t[ok], f[ok]; o = np.lexsort((t, star)); star, t, f = star[o], t[o], f[o]
ptr = np.searchsorted(star, np.arange(NS + 1)); mag = -2.5 * np.log10(f)
x = np.full(len(t), np.nan); xc = np.full(len(t), np.nan); dm = np.full(len(t), np.nan); mx = np.full(NS, np.nan); sc = np.full(NS, np.nan)
for i in range(NS):
    a, b = ptr[i], ptr[i + 1]
    if b - a >= 30:
        m = mag[a:b]; med = np.median(m); md = max(1.4826 * np.median(np.abs(m - med)), 1e-4); v = (m - med) / md; v[np.abs(v) >= 5] = np.nan
        x[a:b] = v; mx[i] = np.nanmean(v); xc[a:b] = (v - mx[i]) / np.nanstd(v); dm[a:b] = np.where(np.isfinite(v), m - med - mx[i] * md, np.nan); sc[i] = md
good = np.isfinite(x)
out("D1. per-star mean of x: percentiles 5/25/50/75/95", np.round(np.nanpercentile(mx, [5, 25, 50, 75, 95]), 3).tolist(), "| mean over stars %.4f | its square %.4f | mean of squares %.4f" % (np.nanmean(mx), np.nanmean(mx) ** 2, np.nanmean(mx ** 2)))
out("    robust scatter of a star (mag): percentiles", np.round(np.nanpercentile(sc, [5, 25, 50, 75, 95]), 4).tolist())
from scipy.spatial import cKDTree
XYZ = Z["xyz"].astype("f8"); U = XYZ / np.linalg.norm(XYZ, axis=1)[:, None]; TU = cKDTree(U); G = Z["g"]; rng = np.random.default_rng(2201)
BINS = ((0, 0.5), (0.5, 2), (2, 5), (5, 10), (30, 180)); DT = ((0, 0.02), (0.02, 0.1), (0.1, 0.5), (0.5, 2.0), (2, 20), (20, 200), (200, 2100))
def floor(v, label, ncen=20000):
    out("   " + label)
    for lo, hi in BINS:
        acc = {d: [0.0, 0.0, 0] for d in DT}; cen = rng.choice(NS, ncen, replace=False)
        for i in cen:
            if hi > 20:
                nb = rng.choice(NS, 40)
            else:
                nb = np.array(TU.query_ball_point(U[i], 2 * np.sin(np.radians(hi) / 2)))
            sep = np.degrees(np.arccos(np.clip(U[nb] @ U[i], -1, 1))); nb = nb[(sep >= lo) & (sep < hi) & (nb != i) & (np.linalg.norm(XYZ[nb] - XYZ[i], axis=1) > 300)]
            if not len(nb):
                continue
            j = nb[rng.integers(len(nb))]; a0, a1, b0, b1 = ptr[i], ptr[i + 1], ptr[j], ptr[j + 1]
            ga, gb = np.isfinite(v[a0:a1]), np.isfinite(v[b0:b1]); ta, xa = t[a0:a1][ga], v[a0:a1][ga]; tb, xb = t[b0:b1][gb], v[b0:b1][gb]
            if not len(ta) or not len(tb):
                continue
            d = np.abs(ta[:, None] - tb[None, :]); pr = xa[:, None] * xb[None, :]
            for (d0, d1) in DT:
                m = (d >= d0) & (d < d1); acc[(d0, d1)][0] += pr[m].sum(); acc[(d0, d1)][1] += (pr[m] ** 2).sum(); acc[(d0, d1)][2] += int(m.sum())
        out("     sep %g-%g deg: " % (lo, hi) + " | ".join("dt %g-%g: %+.1f +- %.1f" % (d0, d1, 1000 * a[0] / max(a[2], 1), 1000 * np.sqrt(a[1]) / max(a[2], 1)) for (d0, d1), a in acc.items()))
out("\nD2. mean product (x 1000) for two stars more than 300 ly apart, by separation and time difference (d)")
floor(x, "x as in the feasibility run (centred on the median)", 6000)
floor(xc, "x centred on its own mean and divided by its own standard deviation")
out("\nD3. all-sky common mode of the mean-centred x: stars measured in the same time bin, by apparent G")
gs = G[star]
for lo, hi in ((0, 11), (11, 12), (12, 13), (13, 14), (14, 15), (15, 17), (0, 99)):
    for W in (0.02, 0.1, 0.5, 5.0):
        m = good & (gs >= lo) & (gs < hi); b = np.floor(t[m] / W).astype(np.int64); u, inv, n = np.unique(b, return_inverse=True, return_counts=True)
        s = np.bincount(inv, xc[m]); k = n >= 20
        # variance of the bin mean beyond 1/n : var_cm = mean( mean^2 - 1/n ) weighted by n
        mean = s[k] / n[k]; vcm = np.average(mean ** 2 - 1.0 / n[k], weights=n[k])
        out("   G %g-%g, bins of %g d: transits %d | bins with >= 20: %d (median %d transits) | common-mode variance %+.4f" % (lo, hi, W, int(m.sum()), int(k.sum()), int(np.median(n[k])) if k.any() else 0, vcm))
open(H("~/d22/DIAG.txt"), "w").write("\n".join(L) + "\n")
