#!/usr/bin/env python3
"""MASKED_CANDIDATE_PREREG Amendment 3 (peak-frequency rule) for D7: for a masked true test (key, clock, k) that no other route
reports, scan the true clock's frequency +-1 resolution element (1/span) in steps of 0.01 on that key's despread series, refine the
power peak parabolically, and apply the registered decision (~/blind/peakrule.verdict): PEAK CANDIDATE iff |d_hat| <= 3 sigma and
|d_hat - d_L| >= 4 sigma for every masking line L (wrong-rate test with p < 1e-4 within 2/span; d_L its offset in resolution
elements), sigma = 0.276/sqrt(r), r from the test's p and decoy count n. Uses d7_fold2.py's geometry (same PREP, KEYS, dry seed).
Usage: d7_peak.py PREP KEYS KEY_INDEX CLOCK K [--dry SEED]"""
import sys, os, math, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import peakrule   # unchanged copy of ~/blind/peakrule.py (sha 62135e23)
PREP, KEYS, KI, CK, KK = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4], int(sys.argv[5]); extra = sys.argv[6:]
here = os.path.dirname(os.path.abspath(__file__)); sys.argv = ["d7_fold2.py", PREP, KEYS, "/tmp/d7peak_unused"] + extra
src = open(f"{here}/d7_fold2.py").read(); exec(src[:src.index("\nt0 = time.time()\n")])   # engine setup only (main loop changed with the merge)
S = despread(Wall[KI:KI + 1]); g0 = GEOM[(CK, 0)]; i0 = int(np.flatnonzero(g0["ks"] == KK)[0]); f0 = float(g0["f"][i0])
p0 = float((fold_p(S, g0)[0, i0]).get() if not CPU else fold_p(S, g0)[0, i0]); n0 = float(g0["n"][i0])
lines = []
for j in range(NW):
    jj = int(MAPS[(CK, "true")][j][i0])
    if jj < 0: continue
    pw = fold_p(S, GEOM[(CK, j + 1)]); pv = float(pw[0, jj].get() if not CPU else pw[0, jj])
    if pv < LINE_P: lines.append(((float(GEOM[(CK, j + 1)]["f"][jj]) - f0) * SPAN, pv))
ph = xp.asarray(BASE[CK] - BASE[CK].min()); Phi = g0["Phi"]; s = S[0]; ds = np.round(np.arange(-1.0, 1.0001, 0.01), 2); P = []
for d in ds:
    arg = 2 * np.pi * (KK + d / Phi) * ph; P.append(float(xp.abs((s * xp.cos(arg)).sum() - 1j * (s * xp.sin(arg)).sum()) ** 2))
P = np.array(P); i = int(np.argmax(P)); dh = ds[i]
if 0 < i < len(P) - 1:
    a_, b_, c_ = P[i - 1], P[i], P[i + 1]; den = a_ - 2 * b_ + c_; dh = ds[i] + (0.5 * (a_ - c_) / den * 0.01 if den != 0 else 0)
r, sig, cand, txt = peakrule.verdict(p0, n0, dh, [l[0] for l in lines])
print(f"key #{KI} {CK} k={KK} f={f0:.5f}: p {p0:.2e} (n {n0:.0f}); masking lines {len(lines)} at d_L = {[round(l[0], 3) for l in lines]} "
      f"(p {[f'{l[1]:.1e}' for l in lines]}); fine-scan peak d_hat {dh:+.4f} res; {txt} -> {'PEAK CANDIDATE' if cand else 'not a peak candidate'}")
