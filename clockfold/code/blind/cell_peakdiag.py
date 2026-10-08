#!/usr/bin/env python3
"""Peak-frequency rule (MASKED_CANDIDATE_PREREG Amendment 3) for ONE CELL of the HMI cell search, using the frozen cell
pipeline's own preparation (fold_fine_family.py, imported: mu > 0.6, geometry regression, 1-d detrend) and its own masking
lines (the cell's 8 clocks x 40 wrong-rate folds, p < 1e-4 within 2/span). Decision function: ~/blind/peakrule.py.
Usage: cell_peakdiag.py NPZ i,j,clock,k [i,j,clock,k ...]"""
import sys, os, math, numpy as np
NPZ, ITEMS = sys.argv[1], sys.argv[2:]
sys.argv = ["fold_fine_family.py", NPZ, "1"]; sys.path.insert(0, os.path.expanduser("~/blind")); sys.path.insert(0, os.path.expanduser("~/sdo"))
import fold_fine_family as F
from peakrule import verdict
SPAN = F.t[-1] - F.t[0]
def diag(i, j, c, k):
    pr = F.prep(i, j)
    if pr is None: print(f"== cell ({i},{j}) {c} k={k}: cell not valid (mu > 0.6 coverage)", flush=True); return
    g, y = pr; b = F.base_for(c, g, i); f0 = k * F.rate_for(c, i); qk = int(np.flatnonzero(F.KS == k)[0])
    P, Phi = F.spectrum(y, b); r, p = F.ptests(P, Phi); p0 = float(p[qk])
    print(f"== cell ({i},{j}) lat {F.lat_of(i):+.0f} {c} k={k} ({24/f0:.4f} h); p {p0:.1e}; 1 res = {1/SPAN:.3e} c/d; {g.sum()} samples", flush=True)
    DL = []
    for c2 in F.CLK:
        b2 = F.base_for(c2, g, i)
        for si in range(1, len(F.SC)):
            fr = F.KS * F.SC[si] * F.rate_for(c2, i); near = np.flatnonzero(np.abs(fr - f0) < F.TOL)
            if not len(near): continue
            P2, Phi2 = F.spectrum(y, b2 * F.SC[si]); _, p2 = F.ptests(P2, Phi2)
            for q in near:
                if p2[q] < F.LINE_P:
                    DL.append((fr[q] - f0) * SPAN)
                    print(f"   masking line: {c2:6s} wrong #{si:2d} (x{F.SC[si]:.4f}) k'={int(F.KS[q])} offset {(fr[q]-f0)*SPAN:+.3f} res  p {p2[q]:.1e}", flush=True)
    dg = np.arange(-1.0, 1.0001, 0.01)
    pw = np.array([abs(np.mean(y * np.exp(-2j * np.pi * k * (1 + d / (SPAN * f0)) * b)))**2 for d in dg]); m = int(np.argmax(pw))
    dm = 0.5 * (pw[m-1] - pw[m+1]) / (pw[m-1] - 2 * pw[m] + pw[m+1]) if 0 < m < len(dg) - 1 else 0.0; dh = dg[m] + 0.01 * dm
    print(f"   fine scan: peak at {dh:+.4f} res; power at 0 / peak = {pw[100] / pw[m]:.3f}", flush=True)
    rr, sg, ok, why = verdict(p0, 112, dh, DL)
    print(f"   AMENDMENT 3: {'PEAK CANDIDATE' if ok else 'not a candidate'} ({why})", flush=True)
for it in ITEMS:
    i, j, c, k = it.split(","); diag(int(i), int(j), c, int(k))
