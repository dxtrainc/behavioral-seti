#!/usr/bin/env python3
"""D6b gate G0-A1 (D6b_AMENDMENT1.txt): the comb measured on the PREPARED series, exactly the input of every fold: y = prep(i, j)
of d6_cells.py (uncorrected, ~/d6/combhmiV_all.npz) and of d6b_cells.py (corrected, ~/d6b/combhmiV_d6b.npz); every valid cell in
rows -45..+25. PASS-1: per row, mean per-cell amplitude 2|mean(y e^{-2 pi i f t})| at the 37 sidebands (1 + n f_syn, n -10..10;
2 + n f_syn, n -6..6); per carrier the five strongest in the uncorrected series fall to <= 20% in every row. PASS-2: summed
spectrum of the prepared series (hourly grid, zero-filled gaps, mean removed): the D6_RESULT comb lines 1.1100, 1.1467, 1.1833,
1.2566, 1.2933, 1.9267 c/d (peak within +-0.003 c/d) each < 10x the median power over 0.5-12 c/d. Both must pass."""
import numpy as np, os, sys, importlib.util
os.environ["FOLD_KMAX"] = "300"
def mod(path, src):
    sys.argv = [path, src, "1", "/dev/null"]; sp = importlib.util.spec_from_file_location(os.path.basename(path)[:-3], path)
    m = importlib.util.module_from_spec(sp); sys.path.insert(0, os.path.dirname(path)); sp.loader.exec_module(m); return m
A = mod(os.path.expanduser("~/d6/d6_cells.py"), os.path.expanduser("~/d6/combhmiV_all.npz"))
B = mod(os.path.expanduser("~/d6b/d6b_cells.py"), os.path.expanduser("~/d6b/combhmiV_d6b.npz"))
FS = 1 / 27.2753; SB = [(1, n) for n in range(-10, 11)] + [(2, n) for n in range(-6, 7)]
t = A.t; h = np.round(t * 24).astype(int); h -= h.min(); N = h.max() + 1; f = np.fft.rfftfreq(N, 1 / 24.0)
rows = [i for i in range(A.NLAT) if -45 <= A.lat_of(i) <= 25]; Pa = np.zeros(len(f)); Pb = np.zeros(len(f)); ok1 = True
for i in rows:
    ra, rb = np.zeros(len(SB)), np.zeros(len(SB)); n = 0
    for j in range(A.NLON):
        pa, pb = A.prep(i, j), B.prep(i, j)
        if pa is None or pb is None: continue
        n += 1
        for q, (hh, k) in enumerate(SB):
            fq = hh + k * FS
            ra[q] += 2 * abs(np.mean(pa[1] * np.exp(-2j * np.pi * fq * t[pa[0]]))); rb[q] += 2 * abs(np.mean(pb[1] * np.exp(-2j * np.pi * fq * t[pb[0]])))
        for (g, y), P in ((pa, Pa), (pb, Pb)):
            x = np.zeros(N); x[h[g]] = y - y.mean(); P += np.abs(np.fft.rfft(x)) ** 2
    if n == 0: print(f"lat {A.lat_of(i):+.0f}: no valid cells"); continue
    ra /= n; rb /= n; worst = []
    for hh in (1, 2):
        idx = [q for q, (c, _) in enumerate(SB) if c == hh]; top = sorted(idx, key=lambda q: -ra[q])[:5]; worst += [rb[q] / ra[q] for q in top]
    rowok = max(worst) <= 0.20; ok1 &= rowok
    print(f"lat {A.lat_of(i):+.0f} ({n} cells): top-5 ratios max {max(worst):.3f} -> {'ok' if rowok else 'FAIL'}; strongest uncorrected "
          + ", ".join(f"{SB[q][0]}{SB[q][1]:+d}: {ra[q]:.1f}->{rb[q]:.2f}" for q in sorted(range(len(SB)), key=lambda q: -ra[q])[:4]) + " m/s", flush=True)
ok2 = True
for name, P in (("uncorrected", Pa), ("corrected", Pb)):
    med = np.median(P[(f > 0.5) & (f < 12)]); s = []
    for L in (1.1100, 1.1467, 1.1833, 1.2566, 1.2933, 1.9267):
        r = P[np.abs(f - L) < 0.003].max() / med; s.append(f"{L:.4f}: {r:.1f}x")
        if name == "corrected" and r >= 10: ok2 = False
    print(f"summed prepared spectrum, {name}: " + "; ".join(s), flush=True)
print(f"G0-A1: PASS-1 {'yes' if ok1 else 'NO'}, PASS-2 {'yes' if ok2 else 'NO'} -> {'PASSED' if ok1 and ok2 else 'FAILED'}")
