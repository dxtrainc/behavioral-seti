#!/usr/bin/env python3
"""D6c G0c (D6c_PREREG GATES; clock-free): (1) the frozen C6 list d6c_notch.txt; (2) the fraction of D6b's counted tests (same data,
same clocks, same harmonics) that C6 removes; (3) the registered injection harmonics checked against C6 (moved if notched)."""
import os, sys, importlib.util, numpy as np
os.environ["FOLD_KMAX"] = "300"; sys.argv = ["d6c_cells.py", "combhmiV_d6b.npz", "1", "/dev/null"]; sys.path.insert(0, os.getcwd())
sp = importlib.util.spec_from_file_location("m", "d6c_cells.py"); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
print(f"C6 list: {len(m.C6L)} lines ({m.C6L.min():.4f}..{m.C6L.max():.4f} c/d); TOL {m.TOL:.3e} c/d (2/T)")
R = np.load(os.path.expanduser("~/d6b/runs/reg_cells.npz"), allow_pickle=True); meta = R["meta"]
f = np.array([int(s.split(",")[3]) * m.rate_for(s.split(",")[2], int(s.split(",")[0])) for s in meta]); hit = m.c6(f)
print(f"D6b counted tests {len(meta)}; removed by C6 {int(hit.sum())} ({100 * hit.mean():.2f}%)")
fam = {}
for s, h in zip(meta, hit): fam.setdefault(s.split(",")[2], []).append(h)
print("  by family: " + ", ".join(f"{k} {100*np.mean(v):.2f}%" for k, v in fam.items()))
def knear(c, P_h): r_ = m.rate_for(c, m.NLAT // 2); return int(m.KS[np.argmin(np.abs(24.0 / (m.KS * r_) - P_h))])
print("registered injection harmonics vs C6 (rate at the middle row, as the injection code):")
for c, k in [("carr", 128), ("carr", 250)] + [(c, knear(c, 5.1)) for c in m.CLK if c != "carr"]:
    fr = k * m.rate_for(c, m.NLAT // 2); print(f"  {c:6s} k={k:3d} f={fr:.5f} c/d: {'NOTCHED - must move' if m.c6(fr)[0] else 'counted'}")
