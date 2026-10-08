#!/usr/bin/env python3
"""[ERRATUM RERUN copy, ERRATUM_CLOCKS_PREREG.txt: true-orbit synodic + sidereal clocks, injections on carr/eq/eqS] VARIANCE FOLD (VARIANCE_FOLD_PREREG.txt, Stage 1 item 1): GOLF velocity, instantaneous power w = r^2 - <r^2>_1d,
r = v - <v>_1d, folded as the mean fold below. Injection: zero-mean noise whose variance is keyed on/off at Carrington k.
Original mean-fold description follows.
Timing-as-carrier, common-mode case (2026-09-27): a delay modulation delta_t(t) applied to all of the Sun's light
reaches a single observer only as a Doppler shift, v = c d(delta_t)/dt. So fold SOHO/GOLF disc-integrated velocity
(26 yr, 20 s, m/s; mean of PM1/PM2, Appourchaux et al. 2018) on the rotation clocks, and quote limits both in m/s and
as the equivalent delay swing A = v P / (2 pi c) for a sinusoidal bit of period P.
Data: GOLF_26y_MEAN.fits (1996-04-11 to 2022-02-28, TAI), gaps (= 0) dropped, averaged to 1-min bins (>= 2 samples).
The p-modes (~3 mHz, 259 c/d) lie above the fastest bit searched (~10 min, 144 c/d).
Clocks: Carrington from the ephemeris (carrington.py; SOHO at L1 is on the Sun-Earth line), equatorial, interior.
Harmonics k = 8..4000 with period < 3.5 d (bits 3.5 d down to ~10 min); M = 16384 phase bins per cycle (2.4 min).
Detrend: 10-d running mean for periods > 1 d, 1-d for shorter. Statistic, masks, calibration as fold_disc16_orb.py:
local off-harmonic decoys, p = (1 + r/n)^-n; 40 wrong clocks map clock-independent lines (p < 1e-4), masked;
leave-one-out calibration; Bonferroni at 0.01. No day notch: GOLF is not ground-based.
Injection: velocity sinusoids at Carrington k = 128 (5.1 h) and k = 2000 (19.6 min), added before detrending.
Usage: fold_golf_vel.py"""
import os, sys, math, time, numpy as np
from astropy.io import fits
sys.path.insert(0, os.path.expanduser("~/radio"))
from carrington import L0_deg
M, ALPHA, C = 16384, 0.01, 299792458.0
J = np.concatenate([np.arange(-60, -4), np.arange(5, 61)])
import sys as _s, os as _o; _s.path.insert(0, _o.path.expanduser("~/radio")); import clocks_true as CT
RATE = dict(CT.RATE)   # ERRATUM_CLOCKS_PREREG: true-orbit synodic + sidereal clocks
rng = np.random.default_rng(11); SC = np.concatenate([[1.0], 1 + rng.choice([-1, 1], 40) * rng.uniform(0.015, 0.025, 40)])
EPS = [float(e) for e in os.environ.get("FOLD_EPS", "0.01,0.03,0.1,0.3").split(",")]
def runmean(tt, x, W):
    c = np.concatenate([[0], np.cumsum(x)]); lo = np.searchsorted(tt, tt - W / 2); hi = np.searchsorted(tt, tt + W / 2, side="right")
    return (c[hi] - c[lo]) / np.maximum(hi - lo, 1)
def ks_for(c):
    k = np.arange(8, 4001); P = 1 / (k * RATE[c]); return k[P < 3.5]
def spec(y, ph):
    ph = ph - ph.min(); Phi = int(math.floor(ph.max())); keep = ph < Phi
    S = np.bincount(np.floor(ph[keep] * M).astype(np.int64), weights=y[keep], minlength=Phi * M)
    return np.abs(np.fft.rfft(S))**2 / keep.sum(), Phi
def tests(Y, ph, ks, rate):
    out_k, out_p = [], []
    for W, sel in ((10.0, ks * rate < 1.0), (1.0, ks * rate >= 1.0)):
        kk = ks[sel]
        if not len(kk): continue
        P, Phi = spec(Y[W], ph); m = kk * Phi; idx = m[:, None] + J[None, :]
        ok = (idx % Phi != 0) & (idx > 0) & (idx < len(P)); null = np.where(ok, P[np.clip(idx, 0, len(P) - 1)], 0).sum(1) / ok.sum(1)
        n = ok.sum(1); r = P[m] / null; out_k.append(kk); out_p.append((1 + r / n) ** (-n.astype(float)))
    return np.concatenate(out_k), np.concatenate(out_p)
if __name__ == "__main__":
    t0 = time.time()
    d = fits.open("/home/dxtra/virgo/GOLF_26y_MEAN.fits")[0].data.astype(float)
    OFF = -(np.datetime64("2010-01-01") - np.datetime64("1996-04-11")).astype(int)          # GOLF start, days since 2010
    mi = np.arange(len(d)) // 3; g = d != 0
    cnt = np.bincount(mi[g], minlength=mi[-1] + 1); s = np.bincount(mi[g], weights=d[g], minlength=mi[-1] + 1)
    ok = cnt >= 2; t = OFF + (np.flatnonzero(ok) + 0.5) / 1440.0; v = s[ok] / cnt[ok]
    print(f"GOLF: {len(v)} 1-min bins ({len(v)/1440:.0f} d of {len(d)*20/86400:.0f}); rms {v.std():.3f} m/s", flush=True)
    L0 = L0_deg(t); frac = (-L0 / 360.0) % 1.0; phic = frac + np.round(t / 27.2753 - frac)
    BASE = CT.bases(t, phic - phic[0])
    def power(vv):
        r = vv - runmean(t, vv, 1.0); w = r**2; w = w - runmean(t, w, 1.0)
        return {10.0: w - runmean(t, w, 10.0), 1.0: w}, r
    Y, R1 = power(v); VAR = float(np.var(R1)); print(f"fluctuation rms after 1-d detrend {math.sqrt(VAR):.3f} m/s", flush=True)
    res = {c: [tests(Y, BASE[c] * sc, ks_for(c), RATE[c]) for sc in SC] for c in RATE}
    print(f"folds done {time.time()-t0:.0f} s", flush=True)
    TOL = 2.0 / (t[-1] - t[0])
    def lines(excl):
        return np.array([k * sc * RATE[c] for c in RATE for si, sc in enumerate(SC) if si > 0 and si != excl
                         for k, p in zip(*res[c][si]) if p < 1e-4])
    def counted(si, L):
        out = []
        for c in RATE:
            ks, p = res[c][si]; f = ks * SC[si] * RATE[c]
            bad = (np.min(np.abs(L[:, None] - f[None, :]), 0) < TOL) if len(L) else np.zeros(len(f), bool)
            out += [(c, int(k), float(pp), float(ff)) for k, pp, ff, b in zip(ks, p, f, bad) if not b]
        return out
    kept = counted(0, lines(None)); thr = ALPHA / len(kept); P = np.array([x[2] for x in kept])
    print(f"tests counted {len(kept)}; Bonferroni p < {thr:.2e}; null check p<0.01 {100*np.mean(P<0.01):.2f}%  p<1e-3 {100*np.mean(P<1e-3):.3f}%")
    for c, k, pp, f in sorted(kept, key=lambda x: x[2])[:8]:
        print(f"  {c:4s} k={k:4d}  period {24*60/f:7.1f} min  p {pp:.2e}  {'DETECTION' if pp < thr else ''}")
    fires, wmin = 0, []
    for si in range(1, len(SC)):
        mp = min(x[2] for x in counted(si, lines(si))); wmin.append(mp); fires += mp < thr
    print(f"leave-one-out calibration: {fires}/40 wrong clocks fire; lowest wrong-clock minima {', '.join(f'{x:.1e}' for x in sorted(wmin)[:3])}")
    # ---- MASKED_CANDIDATE_PREREG.txt (Test 26): true-clock tests removed by the wrong-clock line mask
    thr_use = min(thr, sorted(wmin)[1]) if fires > 1 else thr
    LPL = [(k * sc * RATE[c], p) for c in RATE for si, sc in enumerate(SC) if si > 0 for k, p in zip(*res[c][si]) if p < 1e-4]
    LF = np.array([a for a, b in LPL]); LPv = np.array([b for a, b in LPL]); nmask = 0; flagged = []
    for c in RATE:
        ks, p = res[c][0]
        for k, pp in zip(ks, p):
            f = k * RATE[c]
            if pp >= thr_use or not len(LF): continue
            near = np.abs(LF - f) < TOL
            if not near.any(): continue
            nmask += 1; lmin = LPv[near].min()
            if pp <= 1e-3 * lmin: flagged.append((c, int(k), float(pp), float(f), float(lmin)))
    print(f"MASKED (Test 26): {nmask} true tests below the threshold ({thr_use:.1e}) were removed by the line mask; masked candidates (>= 1e3 stronger than the masking line): {len(flagged)}", flush=True)
    for c, k, pp, f, lmin in sorted(flagged, key=lambda x: x[2])[:10]:
        print(f"  MASKED CANDIDATE {c:5s} k={k:4d} period {1440/f:7.1f} min  p {pp:.1e}  (masking line p {lmin:.1e})", flush=True)
    if fires > 1:
        thr = min(thr, sorted(wmin)[1]); print(f"calibration failed: EMPIRICAL threshold {thr:.2e} (pre-registered rule); tests below it: {int(np.sum(P < thr))}")
    ra = np.abs(R1); ra = ra - runmean(t, ra, 1.0); YA = {10.0: ra - runmean(t, ra, 10.0), 1.0: ra}
    for c, k, pp, f in sorted(kept, key=lambda x: x[2])[:3]:
        print(f"  robust companion |r| at {c} k={k}: p {tests(YA, BASE[c], np.array([k]), RATE[c])[1][0]:.2e}")
    r2 = np.random.default_rng(3)
    for cI in CT.INJ:
      for kinj0 in (128, 2000):
        kinj = CT.k_same(cI, kinj0)
        Pd = 86400 / (kinj * RATE[cI])                                                  # bit period, s
        for eps in EPS:
            hit = 0
            for _ in range(5):
                g = (np.sin(2 * np.pi * kinj * BASE[cI] + r2.uniform(0, 2 * np.pi)) > 0).astype(float)
                vi = v + np.sqrt(eps * VAR * g) * r2.standard_normal(len(v)); Yi, _ = power(vi)
                ks, p = tests(Yi, BASE[cI], np.array([kinj]), RATE[cI]); hit += p[0] < thr
            print(f"  variance injection {cI} k={kinj} (bit {Pd/60:.1f} min): eps {eps:.2f} of fluctuation power keyed on/off -> recovered {hit}/5 "
                  f"[= noise-like signal rms {math.sqrt(eps*VAR)*100:.1f} cm/s]", flush=True)
    print(f"total {time.time()-t0:.0f} s")
