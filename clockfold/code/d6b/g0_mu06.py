#!/usr/bin/env python3
"""D6b gate G0 (D6b_PREREG GATES): artifact removed? Clock-free. Per latitude row -45..+25: mean per-cell amplitude at the 37
sidebands (1 + n f_syn, n -10..10; 2 + n f_syn, n -6..6), measured as comb4.py (all mu > 0.3 samples, 25-sample running-mean
high-pass, amplitude 2|mean(y e^{-2 pi i f t})|), uncorrected vs corrected. PASS-1: for each row and each carrier, the five
sidebands strongest in the UNCORRECTED series fall to <= 20% of their uncorrected amplitude. PASS-2: summed cell spectrum as
comb1.py (hourly grid, zero-filled gaps, mean removed, rows -45..+25, cells with > 20,000 samples at mu > 0.3): the D6_RESULT comb
lines 1.1100, 1.1467, 1.1833, 1.2566, 1.2933, 1.9267 c/d (peak within +-0.003 c/d) each < 10x the median power over 0.5-12 c/d.
G0 PASSES only if both pass. Usage: d6b_g0.py UNCORRECTED.npz CORRECTED.npz"""
import sys, numpy as np
FS = 1 / 27.2753; SB = [(1, n) for n in range(-10, 11)] + [(2, n) for n in range(-6, 7)]
hp = lambda y: y - np.convolve(y, np.ones(25) / 25, "same")
def load(p): Z = np.load(p, allow_pickle=True); return Z["tobs"], Z["t"], Z["cell"].astype(np.float64), Z["mu"], Z["clat"]
t, tg, U, MU, clat = load(sys.argv[1]); _, _, Cc, _, _ = load(sys.argv[2]); rows = [i for i, la in enumerate(clat) if -45 <= la <= 25]
def amps(Cell, i):
    out = np.zeros(len(SB)); n = 0
    for j in range(Cell.shape[2]):
        ok = (MU[:, i, j] > 0.6) & np.isfinite(Cell[:, i, j]) & np.isfinite(U[:, i, j])
        if ok.sum() < 10000: continue
        y = hp(Cell[ok, i, j]); tt = t[ok]; n += 1
        out += [2 * abs(np.mean(y * np.exp(-2j * np.pi * (h + k * FS) * tt))) for h, k in SB]
    return out / max(n, 1)
ok1 = True
for i in rows:
    a0, a1 = amps(U, i), amps(Cc, i); worst = []
    for h in (1, 2):
        idx = [q for q, (hh, _) in enumerate(SB) if hh == h]; top = sorted(idx, key=lambda q: -a0[q])[:5]
        worst += [a1[q] / a0[q] for q in top]
    rowok = max(worst) <= 0.20; ok1 &= rowok
    print(f"lat {clat[i]:+3d}: top-5 sideband ratios corrected/uncorrected max {max(worst):.3f} -> {'ok' if rowok else 'FAIL'}; "
          f"mean sideband amp {a0.mean():.2f} -> {a1.mean():.2f} m/s", flush=True)
h = np.round(tg * 24).astype(int); h -= h.min(); N = h.max() + 1; f = np.fft.rfftfreq(N, 1 / 24.0)
def summed(Cell):
    P = np.zeros(len(f))
    for i in rows:
        for j in range(Cell.shape[2]):
            y = np.where(MU[:, i, j] > 0.6, Cell[:, i, j], np.nan); ok = np.isfinite(y)
            if ok.sum() > 10000: x = np.zeros(N); x[h[ok]] = y[ok] - y[ok].mean(); P += np.abs(np.fft.rfft(x)) ** 2
    return P
ok2 = True
for name, Cell in (("uncorrected", U), ("corrected", Cc)):
    P = summed(Cell); med = np.median(P[(f > 0.5) & (f < 12)]); s = []
    for L in (1.1100, 1.1467, 1.1833, 1.2566, 1.2933, 1.9267):
        w = np.abs(f - L) < 0.003; r = P[w].max() / med; s.append(f"{L:.4f}: {r:.1f}x")
        if name == "corrected" and r >= 10: ok2 = False
    print(f"summed cell spectrum, {name}: " + "; ".join(s), flush=True)
print(f"G0: PASS-1 {'yes' if ok1 else 'NO'}, PASS-2 {'yes' if ok2 else 'NO'} -> {'PASSED' if ok1 and ok2 else 'FAILED'}")
