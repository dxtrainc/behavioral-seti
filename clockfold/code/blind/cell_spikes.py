#!/usr/bin/env python3
"""Flare-spike dominance in the AIA 1700 A CELL series, on exactly the residual the cell search folds (fold_fine_family.prep:
mu > 0.6, geometry regression, 1-d detrend). Per cell: share of the variance carried by the top 0.1% of samples, rms over
robust sigma, max |z| in robust sigma, fraction beyond 5 robust sigma. Compared with the disc (93%, 6.1, 2700, 1.5%).
Usage: cell_spikes.py DIR NSAMPLE(0 = all) [NPROC]"""
import sys, os, numpy as np
from multiprocessing import Pool
DIR, NS = sys.argv[1], int(sys.argv[2]); NPROC = int(sys.argv[3]) if len(sys.argv) > 3 else 24
sys.argv = ["fold_fine_family.py", DIR, "1"]; sys.path.insert(0, os.path.expanduser("~/blind")); sys.path.insert(0, os.path.expanduser("~/sdo"))
import fold_fine_family as F
def stats(ij):
    pr = F.prep(*ij)
    if pr is None: return None
    g, y = pr; med = np.median(y); mad = 1.4826 * np.median(np.abs(y - med)); z = np.abs(y - med) / mad; e = (y - med)**2
    top = np.sort(e)[::-1][:max(1, len(y) // 1000)].sum() / e.sum()
    return ij, len(y), float(top), float(np.std(y) / mad), float(z.max()), float(np.mean(z > 5))
if __name__ == "__main__":
    cells = [(i, j) for i in range(F.NLAT) for j in range(F.NLON)]
    if NS: cells = [cells[q] for q in np.random.default_rng(5).choice(len(cells), NS, replace=False)]
    with Pool(NPROC) as pool: res = [r for r in pool.map(stats, cells) if r is not None]
    top = np.array([r[2] for r in res]); rr = np.array([r[3] for r in res]); zm = np.array([r[4] for r in res]); f5 = np.array([r[5] for r in res])
    print(f"{os.path.basename(DIR)}: {len(res)} valid cells of {len(cells)} examined")
    for name, v in (("variance share of the top 0.1% of samples", top), ("rms / robust sigma", rr), ("max |z| (robust sigma)", zm), ("fraction beyond 5 robust sigma", f5)):
        q = np.quantile(v, [0.1, 0.5, 0.9, 1.0]); print(f"  {name:42s} 10%/50%/90%/max: " + " / ".join(f"{x:.3g}" for x in q))
    print(f"  cells with top-0.1% share > 50%: {np.mean(top > 0.5)*100:.1f}%;  > 25%: {np.mean(top > 0.25)*100:.1f}%")
    for r in sorted(res, key=lambda r: -r[2])[:5]: print(f"  worst: cell {r[0]} lat {F.lat_of(r[0][0]):+.1f}: top-0.1% share {r[2]:.2f}, max {r[4]:.0f} sigma, N {r[1]}")
