#!/usr/bin/env python3
"""[SENSITIVITY SWEEP, SENS_CURVES_PREREG.txt + SENS_CURVES_IMPL3.txt] The p-mode-clock 10-deg cell search (fold_pmode_multi_fast.py
on comb1700_golf.npz, PMODE_KMIN=10, 12-min AIA 1700 A, 2010-2022) never measured a sensitivity. This loads that pipeline's
own definitions (data, GOLF clock, fold, cell regression; executed up to its wrong-clock section, so the search itself is not
rerun), injects a phase-locked SINE (as the other cell sweeps) at bits of k p-mode cycles into the raw log brightness of 12
random valid cells, and counts recovery at the registered Bonferroni threshold 9.35e-8 (fold_multi_pmode_fast_RESULT.txt).
Usage: pmode_cells_sweep.py [NPROC]"""
import os, sys, math, numpy as np
from multiprocessing import Pool
NPROC = int(sys.argv[1]) if len(sys.argv) > 1 else 16
os.environ["PMODE_KMIN"] = "10"; os.chdir(os.path.expanduser("~/sdo"))
SRC = open("fold_pmode_multi_fast.py").read(); SRC = SRC[:SRC.index("NW = 40; LINE_P = 1e-4")]
sys.argv = ["fold_pmode_multi_fast.py", "comb1700_golf.npz"]; exec(compile(SRC, "fold_pmode_multi_fast.py[defs]", "exec"))
THR = 9.35e-8; KSW = [10, 16, 25, 40, 64, 101, 161, 256]; EPS = [1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2]
cell, mu = Z["cell"], Z["mu"]
valid = [(i, j) for i in range(cell.shape[1]) for j in range(cell.shape[2])
         if (ok & np.isfinite(cell[:, i, j]) & np.isfinite(mu[:, i, j])).sum() >= 0.25 * len(t)]
rr = np.random.default_rng(7); PICK = [valid[q] for q in rr.choice(len(valid), 12, replace=False)]
def job(a):
    k, eps = a; hits = 0; r2 = np.random.default_rng(100 * k + int(round(-math.log10(eps) * 10)))
    for (i, j) in PICK:
        v = cell[:, i, j] + eps * np.sin(2 * math.pi * np.nan_to_num(phm) / k + r2.uniform(0, 2 * math.pi)); m_ = mu[:, i, j]
        gg = ok & np.isfinite(v) & np.isfinite(m_)
        A = np.stack([np.ones(gg.sum()), m_[gg], m_[gg]**2], 1); xc = v[gg] - A @ np.linalg.lstsq(A, v[gg], rcond=None)[0]
        tt = t[gg]; W = 0.25 if k <= 22 else 3.0; y = xc - runmean(tt, xc, W)
        res = [p for kk, r, p in fold(tt, y, phm[gg], [k]) if kk == k]
        hits += bool(res) and res[0] < THR
    return k, eps, hits
if __name__ == "__main__":
    print(f"valid cells {len(valid)}; picked {PICK}; threshold {THR:.2e}; mean p-mode period {P_MEAN:.1f} s", flush=True)
    with Pool(NPROC) as pool: out = pool.map(job, [(k, e) for k in KSW for e in EPS])
    for k, eps, h in out:
        print(f"  SWEEP pmode k={k} (bit {k * P_MEAN / 60:.1f} min) eps {eps:.0e} (fraction of the cell's brightness): recovered in {h}/12", flush=True)
    print("DONE")
