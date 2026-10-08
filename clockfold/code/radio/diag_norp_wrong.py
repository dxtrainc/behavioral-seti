# Which wrong-clock tests fire in the NoRP fold, at which frequencies (c/d) and series? (2026-09-26)
import os, sys, numpy as np
os.environ.setdefault("FOLD_EPS", "3e-4")
sys.argv = ["fold_radio.py", "norp1min.npz", "4"]
import fold_radio as F
from multiprocessing import Pool
with Pool(4) as p: R = dict(p.map(F.job, F.QS))
thr = 2.29e-6; rows = []
for q in F.QS:
    for c in F.RATE:
        for si in range(1, len(F.SC)):
            ks, pv, fr = R[q]["res"][c][si]
            for k, pp, f in zip(ks, pv, fr):
                if pp < 1e-6 and not F.daynotch(np.array([f]))[0]:
                    rows.append((pp, F.FREQS[q], c, si, int(k), f, 24 / f))
rows.sort()
print(f"{len(rows)} wrong-clock tests below 1e-6 (outside the day notches):")
for pp, fq, c, si, k, f, P in rows[:30]:
    print(f"  p {pp:.1e}  {fq:5.0f} MHz  {c:4s} wrong#{si:2d} k={k:3d}  f {f:.5f} c/d  period {P:.4f} h  f*0.99727 {f*0.99727:.4f}  f mod 1 {f%1:.4f}")
