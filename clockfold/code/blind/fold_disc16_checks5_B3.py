#!/usr/bin/env python3
"""[ERRATUM RERUN copy, ERRATUM_CLOCKS_PREREG.txt: true-orbit synodic + sidereal clocks, injections on carr/eq/eqS] 16-year DISC-INTEGRATED rotation-clock search (1700 A, 2010-2025). Same statistic, masks and calibration as the
clock-specific mode: harmonics k = 8..512 of the Carrington, equatorial and interior clocks (periods < 3.5 d; slower is
the Sun's own rotational modulation and is not counted); a 10-d detrend for periods > 1 d, else 1 d; local off-harmonic
decoys, p = (1+r/n)^-n; SDO orbital harmonics and the lines 40 wrong-rate clocks find (p < 1e-4) are masked;
leave-one-out calibration; injection at Carrington k = 128. No per-cell geometry: the whole disc is always in view.
ORBITAL FIT (2026-09-26): the disc record carries SDO's geosynchronous-orbit signal (p ~ 1e-59 at 24 h in 2014), which
inflated the local decoy null (0% of tests below p = 0.01 without it). Before folding, a Fourier series in orbital phase
(period 0.99727 d, 8 harmonics, plus a linear trend) is fitted and removed separately in each Carrington rotation, so its
amplitude can drift. That notches +-1.5/27.27 c/d around each orbital harmonic, and tests there are masked. Injected
signals go in BEFORE the fit, so any absorption is charged to the sensitivity.
WINDOWS (amended 2026-09-26): the fit windows were Carrington rotations, so every window join fell at Carrington phase 0.
On the HMI disc-mean |B| (11% rms rotational swing) the joins left a residual that repeats every rotation and put power
on every Carrington harmonic: 22% of tests below p = 0.01, 5/40 wrong clocks firing, p down to 5e-10. Default is now
fixed 27-d windows, which are NOT locked to any tested clock (DISC_WIN=carr restores the old behaviour, none skips the
fit; none fails calibration on both series because the orbital line then leaks into the wrong clocks).
Usage: fold_disc16_orb.py [COMBINED.npz]   env: FOLD_KMAX, FOLD_EPS, DISC_WIN"""
import math, sys, numpy as np
Z = np.load(sys.argv[1] if len(sys.argv) > 1 else "comb1700_all.npz"); t = Z["tobs"]; phic = Z["phic"] - Z["phic"][0]
x0 = np.log(Z["disc"]); g = np.isfinite(x0); t, phic, x0 = t[g], phic[g], x0[g]
SIDDAY = 0.99727
import os as _o; _wm = _o.environ.get("DISC_WIN", "t27")       # orbital-fit windows (see WINDOWS note in the docstring)
if _wm == "carr": WIN = np.floor(phic).astype(int)
elif _wm == "none": WIN = None
else: WIN = np.floor((t - t[0]) / float(_wm[1:]) + 0.37).astype(int)
print("orbital-fit windows:", _wm, flush=True)
def orbfit(x):
    if WIN is None: return x.copy()
    out = x.copy(); po = 2 * np.pi * t / SIDDAY
    for w in np.unique(WIN):
        s_ = WIN == w
        if s_.sum() < 200: out[s_] = np.nan; continue
        A = np.column_stack([np.ones(s_.sum()), t[s_] - t[s_].mean()] + [f(n * po[s_]) for n in range(1, 9) for f in (np.cos, np.sin)])
        out[s_] = x[s_] - A @ np.linalg.lstsq(A, x[s_], rcond=None)[0]
    return out
xr = orbfit(x0); ok_ = np.isfinite(xr); print(f"orbital fit: {len(np.unique(WIN))} rotations, residual rms {np.nanstd(xr):.2e} vs raw-detrended", flush=True)
t, phic, x0, xr = t[ok_], phic[ok_], x0[ok_], xr[ok_]; WIN = None if WIN is None else WIN[ok_]
import sys as _s, os as _o; _s.path.insert(0, _o.path.expanduser("~/radio")); import clocks_true as CT
RATE = dict(CT.RATE)   # ERRATUM_CLOCKS_PREREG: true-orbit synodic + sidereal clocks
BASE = CT.bases(t, phic)
KS = np.arange(8, int(__import__("os").environ.get("FOLD_KMAX", "512")) + 1); M = 2048; J = np.concatenate([np.arange(-60, -4), np.arange(5, 61)])
rng = np.random.default_rng(11); SC = np.concatenate([[1.0], 1 + rng.choice([-1, 1], 40) * rng.uniform(0.015, 0.025, 40)])
TOL = 2.0 / (t[-1] - t[0]); NOTCH = 1.5 / 27.2753
def runmean(tt, x, W):
    c = np.concatenate([[0], np.cumsum(x)]); lo = np.searchsorted(tt, tt - W / 2); hi = np.searchsorted(tt, tt + W / 2, side="right")
    return (c[hi] - c[lo]) / np.maximum(hi - lo, 1)
Y = {10.0: xr - runmean(t, xr, 10.0), 1.0: xr - runmean(t, xr, 1.0)}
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
def orbital(f): n = round(f * SIDDAY); return n >= 1 and abs(f - n / SIDDAY) < max(TOL, NOTCH)
allres = {c: [tests(c, s) for s in SC] for c in RATE}
tm = 0.5 * (t[0] + t[-1])
for cc, kk in (("eqS", 12), ("eqS", 36), ("eqS", 60)):
    p_all = tests(cc, 1.0, only=kk)[0][1]; hv = []
    for sel in (t < tm, t >= tm):
        th, xh = t[sel], x0[sel]; wh = WIN[sel]
        po = 2 * np.pi * th / SIDDAY; xr_h = xh.copy()
        for w in np.unique(wh):
            s_ = wh == w
            if s_.sum() < 200: xr_h[s_] = np.nan; continue
            Am = np.column_stack([np.ones(s_.sum()), th[s_] - th[s_].mean()] + [f(n * po[s_]) for n in range(1, 9) for f in (np.cos, np.sin)])
            xr_h[s_] = xh[s_] - Am @ np.linalg.lstsq(Am, xh[s_], rcond=None)[0]
        ok = np.isfinite(xr_h); th, xr_h = th[ok], xr_h[ok]; yh = xr_h - runmean(th, xr_h, 10.0 if kk * RATE[cc] < 1.0 else 1.0)
        ph = BASE[cc][sel][ok]; ph = ph - ph.min(); Phi = int(math.floor(ph.max())); keep = ph < Phi
        S = np.bincount(np.floor(ph[keep] * M).astype(np.int64), weights=yh[keep], minlength=Phi * M); P = np.abs(np.fft.rfft(S))**2
        m = kk * Phi; idx = m + J; okd = (idx % Phi != 0) & (idx > 0) & (idx < len(P)); r = P[m] / P[idx[okd]].mean(); n = okd.sum()
        hv.append((1 + r / n) ** (-n))
    z = 2 * np.mean(Y[10.0 if kk * RATE[cc] < 1.0 else 1.0] * np.exp(-2j * np.pi * kk * BASE[cc])); f = kk * RATE[cc]
    print("B3disc %s k=%d (%.4f h, %.4f c/d): p %.1e; halves %.1e %.1e; fundamental |z| %.3e (sine amp %.3e; square amp %.3e); phase %+.3f cyc" % (cc, kk, 24 / f, f, p_all, hv[0], hv[1], abs(z), abs(z), abs(z) * np.pi / 4, np.angle(z) / (2 * np.pi)), flush=True)
raise SystemExit

lines = lambda excl: np.array([f for c in RATE for si in range(1, len(SC)) if si != excl for k, p, f in allres[c][si] if p < 1e-4])
L = lines(None)
kept = [(c, k, p, f) for c in RATE for k, p, f in allres[c][0] if not orbital(f) and not (len(L) and np.min(np.abs(L - f)) < TOL)]
thr = 0.01 / len(kept); P = np.array([q[2] for q in kept])
print(f"disc, 16 yr, orbital signal removed: {len(t)} frames; {len(kept)} tests counted; Bonferroni p < {thr:.2e}; null p<0.01 {100*np.mean(P<0.01):.2f}%")
for c, k, p, f in sorted(kept, key=lambda q: q[2])[:6]:
    print(f"  {c:5s} k={k:3d}  period {24/f:7.2f} h  p {p:.2e}  {'DETECTION' if p < thr else ''}")
fires = 0
for sj in range(1, len(SC)):
    Lj = lines(sj); mp = min([p for c in RATE for k, p, f in allres[c][sj] if not orbital(f) and not (len(Lj) and np.min(np.abs(Lj - f)) < TOL)] + [1])
    fires += mp < thr
print(f"leave-one-out calibration: {fires}/40 wrong clocks fire")
# ---- MASKED_CANDIDATE_PREREG.txt (Test 26): true-clock tests removed by the wrong-clock line mask
wm = []
for sj in range(1, len(SC)):
    Lj = lines(sj); wm.append(min([p for c in RATE for k, p, f in allres[c][sj] if not orbital(f) and not (len(Lj) and np.min(np.abs(Lj - f)) < TOL)] + [1]))
wm = sorted(wm); thr_use = min(thr, wm[1]) if fires > 1 else thr
LPL = [(f, p) for c in RATE for si in range(1, len(SC)) for k, p, f in allres[c][si] if p < 1e-4]
LF = np.array([a for a, b in LPL]); LPv = np.array([b for a, b in LPL]); nmask = 0; flagged = []
for c in RATE:
    for k, p, f in allres[c][0]:
        if p >= thr_use or orbital(f) or not len(LF): continue
        near = np.abs(LF - f) < TOL
        if not near.any(): continue
        nmask += 1; lmin = LPv[near].min()
        if p <= 1e-3 * lmin: flagged.append((c, int(k), float(p), float(f), float(lmin)))
print(f"MASKED (Test 26): {nmask} true tests below the threshold ({thr_use:.1e}) were removed by the line mask; "
      f"masked candidates (>= 1e3 stronger than the masking line): {len(flagged)}; wrong-clock minima (lowest 3) {', '.join(f'{x:.1e}' for x in wm[:3])}", flush=True)
for c, k, p, f, lmin in sorted(flagged, key=lambda x: x[2])[:10]:
    print(f"  MASKED CANDIDATE {c:6s} k={k:3d} period {24/f:7.2f} h  p {p:.1e}  (masking line p {lmin:.1e})", flush=True)
r2 = np.random.default_rng(3)
for cI in CT.INJ:
  kI = CT.k_same(cI, 128)
  for eps in [float(e) for e in __import__("os").environ.get("FOLD_EPS", "3e-6,1e-5,3e-5,1e-4").split(",")]:
    hit = 0
    for _ in range(10):
        xi = orbfit(x0 + eps * np.sin(2 * math.pi * kI * BASE[cI] + r2.uniform(0, 2 * math.pi)))
        yi = {10.0: xi - runmean(t, xi, 10.0), 1.0: xi - runmean(t, xi, 1.0)}
        hit += tests(cI, 1.0, y=yi, only=kI)[0][1] < thr
    print(f"  injection eps {eps:.0e} of disc brightness at {cI} k={kI} (5.1 h): recovered {hit}/10")
