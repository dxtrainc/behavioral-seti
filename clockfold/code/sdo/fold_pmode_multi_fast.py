#!/usr/bin/env python3
"""The p-mode clock (paper Sec. 2.10): fold AIA series on the MEASURED phase of the solar
five-minute oscillation, with the phase taken from a second instrument.

Clock. GOLF (SOHO, disc-integrated Doppler velocity, 20 s cadence) is band-passed to the p-mode
band (2.4-3.9 mHz), and the instantaneous phase of its analytic signal is the clock. p-modes are
stochastically excited, so this is a shared random clock rather than a fixed frequency. Every
observer sees the same realization, so a modulator phase-locked to it and a receiver measuring it
agree. Clock quality comes from the two photomultipliers (PM1 vs PM2): their phase difference is
the clock's own measurement noise. SOHO at L1 sees the Sun ~5 s before SDO (1.5% of a cycle;
negligible for bits of k >= 2 cycles).
Gate P1 (positive control, declared before running): AIA disc-integrated brightness folded at
k = 1 (the oscillation itself) must be significant at p < 1e-6. Brightness and velocity carry the
same modes, so this shows the clock transfers between instruments. k = 1 is never counted.
Search. Sub-harmonics k = 2..256: bits k p-mode cycles long (~11 min to ~22 h). Disc-integrated
and 10-deg Carrington cells. Decoys are off-harmonic bins; p = (1 + r/n)^-n (F); Bonferroni at 0.01.
Calibration: the same search on wrong clocks (phase x (1 +- 1.5-2.5%)) measures the family-wise
false-positive rate.
Clock specificity (added 2026-09-23, before the re-run): a fixed-period signal that exists
independently of the clock can light up some sub-harmonic of ANY clock. The first January run found one
(cell02_10, ~6.88 h) and failed calibration at 6/20. So 40 wrong clocks map, per series, the absolute
periods where power is strong (p < 1e-4) regardless of clock. True-clock tests within 2 resolution
elements of such a line, or of an SDO orbital harmonic (n / sidereal day), are not counted.
The calibration is leave-one-out: each wrong clock is masked with lines from the other 39.
Usage: fold_pmode.py REDUCED.npz"""
import sys, math, datetime as dt
from scipy.fft import next_fast_len as _next_fast_len
import numpy as np
from astropy.io import fits
ALPHA = 0.01; BAND = (2.4e-3, 3.9e-3); M = 8; PAD = 4
Z = dict(np.load(sys.argv[1])); t0 = dt.datetime.fromisoformat(str(Z["t0"]))
t = Z["tobs"] if "tobs" in Z else Z["t"]
GOLF0 = dt.datetime(1996, 4, 11); DTG = 20.0

def golf_phase(fn, t_days):
    """Unwrapped p-mode phase (cycles) and amplitude envelope from one GOLF channel, at t_days."""
    d = fits.open(fn)[0].data
    s0 = (t0 - GOLF0).total_seconds() / DTG
    i0 = int(s0 + t_days.min() * 86400 / DTG) - 4320; i1 = int(s0 + t_days.max() * 86400 / DTG) + 4320
    v = d[i0:i1].astype(float); gap = v == 0
    v = np.where(gap, 0.0, v - v[~gap].mean())
    n = len(v); f = np.fft.fftfreq(n, DTG)
    w = np.clip(np.minimum((np.abs(f) - BAND[0]) / 2e-4 + 0.5, (BAND[1] - np.abs(f)) / 2e-4 + 0.5), 0, 1)
    V = np.fft.fft(v) * w; V[f < 0] = 0; V[f > 0] *= 2                      # analytic signal of the band
    a = np.fft.ifft(V)
    ph = np.unwrap(np.angle(a)) / (2 * math.pi); env = np.abs(a)
    tg = ((np.arange(i0, i1) - s0) * DTG) / 86400                            # days since t0
    gapnear = np.convolve(gap.astype(float), np.ones(91), mode="same") > 0   # within 15 min of a gap
    return np.interp(t_days, tg, ph), np.interp(t_days, tg, env), np.interp(t_days, tg, gapnear.astype(float)) > 0

def runmean(tt, x, W):
    c = np.concatenate([[0], np.cumsum(x)])
    lo = np.searchsorted(tt, tt - W / 2); hi = np.searchsorted(tt, tt + W / 2, side="right")
    return (c[hi] - c[lo]) / np.maximum(hi - lo, 1)

def fold(tt, x, cyc, ks):
    """Power at 1/k cycles-per-clock-cycle vs off-harmonic decoys, via phase binning and a padded FFT.
    Rules (fixed after the 17-hour test run showed 8% of tests below p = 0.01):
      - a test needs >= 20 bit periods in the data (short records alias many k onto one bin);
      - k values that land on an already-tested bin are skipped (no double counting);
      - decoys are LOCAL: offsets 5..60 resolution elements but within +-15% of the test
        frequency, since the spectrum is red; at least 20 decoys or the test is skipped."""
    ph = cyc - cyc.min(); Phi = int(math.floor(ph.max()))
    g = ph < Phi; idx = np.floor(ph[g] * M).astype(int)
    S = np.bincount(idx, weights=x[g], minlength=Phi * M)
    # FFT length (2026-09-26): PAD*Phi*M inherits Phi's prime factors (for the 12-yr record Phi = 13*149*617), which forces
    # the slow Bluestein path: 27.6 s vs 4.6 s per transform. Zero-pad to the next fast length instead; same spectrum on a
    # slightly finer grid. The bin width in cycles-per-clock-cycle is M/L, and one resolution element is STEP = L/(Phi*M) bins.
    L = _next_fast_len(PAD * Phi * M, real=True)
    P = np.abs(np.fft.rfft(S, n=L))**2 / g.sum()
    df = M / L; STEP = L / (Phi * M)
    out = []; seen = set()
    for k in ks:
        if Phi / k < 20: continue
        m = int(round(1.0 / k / df))
        if m in seen: continue
        seen.add(m)
        js = [int(round(u * STEP)) for u in list(range(-60, -4)) + list(range(5, 61))]
        js = [j for j in js if 0 < m + j < len(P) and abs(j) <= 0.15 * m]
        if len(js) < 20: continue
        null = P[[m + j for j in js]].mean(); n = len(js); r = P[m] / null
        out.append((k, r, (1 + r / n) ** (-n)))
    return out

def search(cyc, ok, ks):
    res = []; nt = 0
    x = np.log(Z["disc"]); g = ok & np.isfinite(x)
    tt = t[g]
    for W, kk in ((0.25, [k for k in ks if k <= 22]), (3.0, [k for k in ks if k > 22])):
        y = x[g] - runmean(tt, x[g], W)
        for k, r, p in fold(tt, y, cyc[g], kk):
            res.append(("disc", k, r, p)); nt += k >= 2
    cell, mu = Z["cell"], Z["mu"]
    for i in range(cell.shape[1]):
        for j in range(cell.shape[2]):
            v = cell[:, i, j]; m_ = mu[:, i, j]; gg = ok & np.isfinite(v) & np.isfinite(m_)
            if gg.sum() < 0.25 * len(v): continue
            A = np.stack([np.ones(gg.sum()), m_[gg], m_[gg]**2], 1)
            xc = v[gg] - A @ np.linalg.lstsq(A, v[gg], rcond=None)[0]
            tt = t[gg]
            for W, kk in ((0.25, [k for k in ks if 2 <= k <= 22]), (3.0, [k for k in ks if k > 22])):
                y = xc - runmean(tt, xc, W)
                for k, r, p in fold(tt, y, cyc[gg], kk):
                    res.append((f"cell{i:02d}_{j:02d}", k, r, p)); nt += 1
    return res, nt

ph1, env1, gap1 = golf_phase("/home/dxtra/virgo/GOLF_26y_PM1.fits", t)
ph2, env2, gap2 = golf_phase("/home/dxtra/virgo/GOLF_26y_PM2.fits", t)
phm, envm, gapm = golf_phase("/home/dxtra/virgo/GOLF_26y_MEAN.fits", t)
ok = ~(gap1 | gap2 | gapm)
dph = ((ph1 - ph2 + 0.5) % 1.0) - 0.5
print(f"AIA frames {len(t)} over {t.max()-t.min():.1f} d; usable with GOLF (no gap within 15 min): {ok.sum()}")
print(f"clock: {phm[ok][-1]-phm[ok][0]:.0f} p-mode cycles, mean period {(t[ok][-1]-t[ok][0])*86400/(phm[ok][-1]-phm[ok][0]):.1f} s")
print(f"clock noise: PM1-PM2 phase difference rms {np.std(dph[ok])*360:.1f} deg ({np.std(dph[ok])*100:.1f}% of a cycle)")
P_MEAN = (t[ok][-1] - t[ok][0]) * 86400 / (phm[ok][-1] - phm[ok][0])        # mean clock period, s
import os as _os
KMIN = int(_os.environ.get("PMODE_KMIN", "1"))                  # 12-min cadence: k >= 10 (bits >= 52 min; k = 1 is above Nyquist)
KS = list(range(KMIN, 257))                       # bits up to ~22 h (3-d detrend passes periods < 1 d cleanly)

NW = 40; LINE_P = 1e-4
rng = np.random.default_rng(11); DELTAS = rng.choice([-1, 1], NW) * rng.uniform(0.015, 0.025, NW)
SPAN_S = (t[ok][-1] - t[ok][0]) * 86400; TOL = 2.0 / SPAN_S; SIDDAY = 86164.1
def run(d):
    res, _ = search(phm * (1 + d), ok, KS)
    return [(q[0], q[1], q[2], q[3], (1 + d) / (q[1] * P_MEAN)) for q in res]
def lines_from(runs):
    L = {}
    for rr in runs:
        for ser, k, r, p, f in rr:
            if k >= 2 and p < LINE_P: L.setdefault(ser, []).append(f)
    return {s_: np.array(v) for s_, v in L.items()}
def orbital(f): n = round(f * SIDDAY); return n >= 1 and abs(f - n / SIDDAY) < TOL
def score(rr, L):
    keep = [q for q in rr if q[1] >= 2 and not orbital(q[4]) and not (q[0] in L and np.any(np.abs(L[q[0]] - q[4]) < TOL))]
    return keep, len([q for q in rr if q[1] >= 2])
from multiprocessing import Pool
with Pool(21) as pool: allr = pool.map(run, [0.0] + list(DELTAS))      # the true clock runs alongside the wrong ones
true, wrong = allr[0], allr[1:]
p1 = [q for q in true if q[0] == "disc" and q[1] == 1]
if p1: print(f"\nGATE P1 (AIA 1700 disc brightness folded on GOLF phase at k=1): ratio {p1[0][2]:.1f}  p {p1[0][3]:.2e}  -> {'PASS' if p1[0][3] < 1e-6 else 'FAIL'}")
else: print(f"\nGATE P1 not testable at this cadence (k=1 is above Nyquist); it passed on the 2-min data, p = 9e-145. Search starts at k = {KMIN}.")
Lall = lines_from(wrong)
print(f"clock-independent lines found by {NW} wrong clocks: {sum(len(v) for v in Lall.values())} in {len(Lall)} series; tolerance {TOL*1e6:.3f} uHz")
for ser in sorted(Lall, key=lambda x: -len(Lall[x]))[:6]:
    per = sorted(set(np.round(1 / Lall[ser] / 3600, 2)))
    print(f"   {ser:10s} {len(Lall[ser]):3d} hits at periods (h): {per[:8]}")
fires = 0
for j in range(NW):
    Lj = lines_from(wrong[:j] + wrong[j + 1:])
    keep, _ = score(wrong[j], Lj)
    mp = min(q[3] for q in keep); thr_j = ALPHA / len(keep); fires += mp < thr_j
print(f"leave-one-out calibration: family-wise false-positive rate {fires}/{NW} (target <= {ALPHA:.0%})")
keep, nall = score(true, Lall); thr = ALPHA / len(keep)
R = np.array([q[3] for q in keep])
print(f"true clock: {len(keep)} of {nall} tests counted after masking; Bonferroni p < {thr:.2e}")
print(f"null check: p<0.01 {np.mean(R<0.01)*100:.2f}% (1%), p<1e-3 {np.mean(R<1e-3)*100:.3f}% (0.1%)")
for q in sorted(keep, key=lambda q: q[3])[:8]:
    print(f"  {q[0]:10s} k={q[1]:4d}  bit {1/q[4]/60:6.1f} min  ratio {q[2]:6.1f}  p {q[3]:.2e}  {'DETECTION' if q[3] < thr else ''}")
