"""Blind round 10, analyst check on the BLINDED B3 cell only: cell (9,15) eqS k=163 (and 3k) - halves + amplitude, using the
frozen cell pipeline's own prep and statistic."""
import sys, os, math, numpy as np
sys.argv = ["fold_fine_family.py", os.path.expanduser("~/blind/round10/B3.npz"), "1"]; sys.path.insert(0, os.path.expanduser("~/blind"))
import fold_fine_family as F
i, j = 9, 15; g, y = F.prep(i, j); t = F.t[g]; tm = 0.5 * (t[0] + t[-1])
for c, k in (("eqS", 163), ("eqS", 489)):
    if k not in F.KS: print(f"B3 cell ({i},{j}) {c} k={k}: outside the tested range"); continue
    b = F.base_for(c, g, i); q = int(np.flatnonzero(F.KS == k)[0])
    P, Phi = F.spectrum(y, b); _, p = F.ptests(P, Phi); hv = []
    for m in (t < tm, t >= tm):
        Ph, Phih = F.spectrum(y[m], b[m]); _, ph = F.ptests(Ph, Phih); hv.append(ph[q])
    z = 2 * np.mean(y * np.exp(-2j * np.pi * k * b))
    print(f"B3 cell ({i},{j}) lat {F.lat_of(i):+.0f} {c} k={k} ({24/(k*F.rate_for(c, i)):.3f} h): p {p[q]:.1e}; halves {hv[0]:.1e} {hv[1]:.1e}; |z| {abs(z):.3e} (sine {abs(z):.3e}; square {abs(z)*math.pi/4:.3e}); phase {np.angle(z)/(2*np.pi):+.3f}", flush=True)
