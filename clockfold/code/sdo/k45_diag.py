"""Diagnose the 16-year flag: lat +5, Carrington k=45 (14.55 h). Four checks, all on the combined 10-deg record.
(a) does the cell's VIEWING ANGLE (mu) series itself carry power at carr k=45?
(b) does the brightness power survive a richer mu model (degree-6 polynomial) and a central-disc-only cut (mu > 0.6)?
(c) how many cells in each latitude band show carr k=45 at p < 1e-4 (band-wide = geometric)?
(d) halves: 2010-2017 vs 2018-2025 separately."""
import os, math, numpy as np
D = "comb1700_cells10"
t = np.load(os.path.join(D, "tobs.npy")); phic = np.load(os.path.join(D, "phic.npy")); phic = phic - phic[0]
CT = np.load(os.path.join(D, "cellT.npy"), mmap_mode="r"); MT = np.load(os.path.join(D, "muT.npy"), mmap_mode="r")
NLAT, NLON = (int(x) for x in np.load(os.path.join(D, "grid.npy")))
M, J = 2048, np.concatenate([np.arange(-60, -4), np.arange(5, 61)])
def runmean(tt, x, W):
    c = np.concatenate([[0], np.cumsum(x)]); lo = np.searchsorted(tt, tt - W / 2); hi = np.searchsorted(tt, tt + W / 2, side="right")
    return (c[hi] - c[lo]) / np.maximum(hi - lo, 1)
def ptest(y, phi, k):
    ph = phi - phi.min(); Phi = int(math.floor(ph.max())); keep = ph < Phi
    S = np.bincount(np.floor(ph[keep] * M).astype(np.int64), weights=y[keep], minlength=Phi * M)
    P = np.abs(np.fft.rfft(S))**2 / keep.sum(); m = k * Phi; idx = m + J; ok = (idx % Phi != 0)
    null = P[idx[ok]].mean(); n = ok.sum(); r = P[m] / null; return r, (1 + r / n) ** (-n)
def series(q, deg=2, mumin=0.3, sel=None):
    v = np.asarray(CT[q]); m = np.asarray(MT[q]); g = np.isfinite(v) & np.isfinite(m) & (np.nan_to_num(m) > mumin)
    if sel is not None: g &= sel
    A = np.stack([m[g]**d for d in range(deg + 1)], 1); x = v[g] - A @ np.linalg.lstsq(A, v[g], rcond=None)[0]
    return g, x - runmean(t[g], x, 1.0), m[g] - runmean(t[g], m[g], 1.0)
lat = lambda i: -60 + (120 / NLAT) * (i + 0.5); lon = lambda j: (360 / NLON) * (j + 0.5)
i5, j205 = int(round((5 + 60) / (120 / NLAT) - 0.5)), int(round(205 / (360 / NLON) - 0.5)); q = i5 * NLON + j205
print(f"cell lat {lat(i5):+.1f} lon {lon(j205):.1f}")
g, y, mu = series(q)
print(f"(a) viewing angle itself, carr k=45: ratio {ptest(mu, phic[g], 45)[0]:.1f}  p {ptest(mu, phic[g], 45)[1]:.2e}")
print(f"    brightness (baseline quadratic, mu>0.3): p {ptest(y, phic[g], 45)[1]:.2e}")
for deg, mumin in ((6, 0.3), (2, 0.6), (6, 0.6)):
    g2, y2, _ = series(q, deg, mumin); print(f"(b) mu polynomial degree {deg}, mu > {mumin}: p {ptest(y2, phic[g2], 45)[1]:.2e}")
print("(c) cells with carr k=45 at p < 1e-4, by latitude band (36 cells each):")
for i in range(NLAT):
    c = 0
    for j in range(NLON):
        gg, yy, _ = series(i * NLON + j)
        if gg.sum() > 1000 and ptest(yy, phic[gg], 45)[1] < 1e-4: c += 1
    print(f"    lat {lat(i):+6.1f}: {c:2d}/36")
half = t < (dt := 2922)   # 2018-01-01 is day 2922 since 2010-01-01
for name, sel in (("2010-2017", half), ("2018-2025", ~half)):
    g3, y3, _ = series(q, sel=sel); print(f"(d) {name}: p {ptest(y3, phic[g3], 45)[1]:.2e}")
