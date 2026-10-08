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

import os as _o2
_s.path.insert(0, _o2.path.expanduser('~/blind')); from peakrule import verdict
SPAN = t[-1] - t[0]
def peakdiag(cc, kk, W):
    f0 = kk * RATE[cc]
    P0 = tests(cc, 1.0, only=kk)[0][1]; DL = []
    print(f"== {cc} k={kk} ({24/f0:.4f} h); p {P0:.1e}; resolution element 1/span = {1/SPAN:.3e} c/d", flush=True)
    for c in RATE:
        for si in range(1, len(SC)):
            for k, p, f in allres[c][si]:
                if p < 1e-4 and abs(f - f0) < TOL:
                    DL.append((f - f0) * SPAN)
                    print(f"   masking line: {c:5s} wrong #{si:2d} (x{SC[si]:.4f}) k'={k:4d}  offset {(f - f0) * SPAN:+.3f} res  p {p:.1e}", flush=True)
    y = Y[W]; dgrid = np.arange(-1.0, 1.0001, 0.01); pw = []
    for d in dgrid:
        sc = 1 + d / (SPAN * f0); pw.append(abs(np.mean(y * np.exp(-2j * np.pi * kk * sc * BASE[cc])))**2)
    pw = np.array(pw); i = int(np.argmax(pw))
    # parabolic refinement
    if 0 < i < len(pw) - 1:
        a, b, c3 = pw[i - 1], pw[i], pw[i + 1]; di = 0.5 * (a - c3) / (a - 2 * b + c3)
    else: di = 0.0
    print(f"   fine scan: peak at {dgrid[i] + di * 0.01:+.4f} res; power at 0 / peak = {pw[100] / pw[i]:.3f}", flush=True)
    r_, sg, ok, why = verdict(P0, 112, dgrid[i] + di * 0.01, DL); print(f"   AMENDMENT 3: {'PEAK CANDIDATE' if ok else 'not a candidate'} ({why})", flush=True)
for item in _o2.environ["PEAKS"].split(";"):
    cc, kk = item.split(","); kk = int(kk); peakdiag(cc, kk, 1.0 if kk * RATE[cc] >= 1.0 else 10.0)
