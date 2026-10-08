#!/usr/bin/env python3
"""16-year DISC-INTEGRATED rotation-clock search (1700 A, 2010-2025). Same statistic, masks and calibration as the
clock-specific mode: harmonics k = 8..512 of the Carrington, equatorial and interior clocks (periods < 3.5 d; slower is
the Sun's own rotational modulation and is not counted); a 10-d detrend for periods > 1 d, else 1 d; local off-harmonic
decoys, p = (1+r/n)^-n; SDO orbital harmonics and the lines 40 wrong-rate clocks find (p < 1e-4) are masked;
leave-one-out calibration; injection at Carrington k = 128. No per-cell geometry: the whole disc is always in view."""
import math, numpy as np
Z = np.load("comb1700_all.npz"); t = Z["tobs"]; phic = Z["phic"] - Z["phic"][0]
x0 = np.log(Z["disc"]); g = np.isfinite(x0); t, phic, x0 = t[g], phic[g], x0[g]
RATE = {"carr": 1 / 27.2753, "eq": (14.713 - 0.9856) / 360.0, "core": (430e-9 * 86400 * 360 - 0.9856) / 360.0}
BASE = {"carr": phic, "eq": t * RATE["eq"], "core": t * RATE["core"]}
KS = np.arange(8, 513); M = 2048; J = np.concatenate([np.arange(-60, -4), np.arange(5, 61)])
rng = np.random.default_rng(11); SC = np.concatenate([[1.0], 1 + rng.choice([-1, 1], 40) * rng.uniform(0.015, 0.025, 40)])
TOL = 2.0 / (t[-1] - t[0]); SIDDAY = 0.99727
def runmean(tt, x, W):
    c = np.concatenate([[0], np.cumsum(x)]); lo = np.searchsorted(tt, tt - W / 2); hi = np.searchsorted(tt, tt + W / 2, side="right")
    return (c[hi] - c[lo]) / np.maximum(hi - lo, 1)
Y = {10.0: x0 - runmean(t, x0, 10.0), 1.0: x0 - runmean(t, x0, 1.0)}
def tests(c, s, y=None, only=None):
    out = []
    for W, sel in ((10.0, KS * RATE[c] < 1.0), (1.0, KS * RATE[c] >= 1.0)):      # period > 1 d <-> frequency < 1 c/d
        ks = KS[sel] if only is None else np.array([only]) if (only * RATE[c] < 1.0) == (W == 10.0) else np.array([], int)
        if not len(ks): continue
        yy = Y[W] if y is None else y[W]; ph = BASE[c] * s; ph = ph - ph.min(); Phi = int(math.floor(ph.max())); keep = ph < Phi
        S = np.bincount(np.floor(ph[keep] * M).astype(np.int64), weights=yy[keep], minlength=Phi * M)
        P = np.abs(np.fft.rfft(S))**2 / keep.sum(); m = ks * Phi; idx = m[:, None] + J[None, :]
        ok = (idx % Phi != 0) & (idx > 0) & (idx < len(P)); null = np.where(ok, P[np.clip(idx, 0, len(P) - 1)], 0).sum(1) / ok.sum(1)
        n = ok.sum(1); r = P[m] / null; p = (1 + r / n) ** (-n.astype(float))
        out += list(zip(ks, p, ks * s * RATE[c]))
    return out
def orbital(f): n = round(f * SIDDAY); return n >= 1 and abs(f - n / SIDDAY) < TOL
allres = {c: [tests(c, s) for s in SC] for c in RATE}
lines = lambda excl: np.array([f for c in RATE for si in range(1, len(SC)) if si != excl for k, p, f in allres[c][si] if p < 1e-4])
L = lines(None)
kept = [(c, k, p, f) for c in RATE for k, p, f in allres[c][0] if not orbital(f) and not (len(L) and np.min(np.abs(L - f)) < TOL)]
thr = 0.01 / len(kept); P = np.array([q[2] for q in kept])
print(f"disc, 16 yr: {len(t)} frames; {len(kept)} tests counted; Bonferroni p < {thr:.2e}; null p<0.01 {100*np.mean(P<0.01):.2f}%")
for c, k, p, f in sorted(kept, key=lambda q: q[2])[:6]:
    print(f"  {c:5s} k={k:3d}  period {24/f:7.2f} h  p {p:.2e}  {'DETECTION' if p < thr else ''}")
fires = 0
for sj in range(1, len(SC)):
    Lj = lines(sj); mp = min([p for c in RATE for k, p, f in allres[c][sj] if not orbital(f) and not (len(Lj) and np.min(np.abs(Lj - f)) < TOL)] + [1])
    fires += mp < thr
print(f"leave-one-out calibration: {fires}/40 wrong clocks fire")
r2 = np.random.default_rng(3)
for eps in (1e-5, 3e-5, 1e-4):
    hit = 0
    for _ in range(10):
        xi = x0 + eps * np.sin(2 * math.pi * 128 * BASE["carr"] + r2.uniform(0, 2 * math.pi))
        yi = {10.0: xi - runmean(t, xi, 10.0), 1.0: xi - runmean(t, xi, 1.0)}
        hit += tests("carr", 1.0, y=yi, only=128)[0][1] < thr
    print(f"  injection eps {eps:.0e} of disc brightness at carr k=128 (5.1 h): recovered {hit}/10")
