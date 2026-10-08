#!/usr/bin/env python3
"""Sensitivity of the p-mode clock search: inject a signal locked to the GOLF-measured p-mode phase
at sub-harmonic k (bits k cycles long) into the AIA 1700 disc series, and measure the recovery rate
at the clock-specific Bonferroni threshold of the January run (4.68e-7). This reuses fold_pmode.py's
functions and phases; the wrong-clock stage is not re-run."""
import sys, math
src = open("/home/dxtra/sdo/fold_pmode.py").read()
sys.argv = ["fold_pmode.py", "/home/dxtra/sdo/red1700_2min_201401.npz"]
exec(src[:src.index("NW = 40")])
THR = 4.68e-7
x0 = np.log(Z["disc"]); g = ok & np.isfinite(x0); tt = t[g]; base = x0[g] - runmean(tt, x0[g], 0.25)
base3 = x0[g] - runmean(tt, x0[g], 3.0); rng = np.random.default_rng(5)
for k in (4, 16, 64):
    xb = base if k <= 22 else base3
    for eps in (3e-5, 1e-4, 3e-4, 1e-3):
        hit = 0
        for _ in range(20):
            x = xb + eps * np.sign(np.sin(2 * math.pi * phm[g] / k + rng.uniform(0, 2 * math.pi)))   # square-wave bits
            r = fold(tt, x, phm[g], [k])
            hit += bool(r) and r[0][2] < THR
        print(f"k={k:3d} (bit {k*P_MEAN/60:6.1f} min)  eps {eps:.0e} of disc brightness: recovered {hit}/20", flush=True)
