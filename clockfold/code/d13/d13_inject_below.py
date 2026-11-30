"""SUPPLEMENTARY (not registered): Fe II velocity group below the registered grid, 0.03 / 0.01 / 0.003 m/s, same clocks,
5 phases, same threshold. Imports d13_inject.py unchanged."""
import os, sys, numpy as np
sys.argv = ["x", os.path.expanduser("~/d13/series_full"), "/dev/null", "32"]
src = open(os.path.expanduser("~/d13/d13_inject.py")).read(); main = src.split('if __name__ == "__main__":')
exec(main[0])
from multiprocessing import Pool
if __name__ == "__main__":
    ks = FL.ks_for("carr"); sweep = []
    for kt in np.geomspace(ks[0], ks[-1], 8):
        for d in sorted(range(-10, 11), key=abs):
            kk = int(round(kt)) + d; f = kk * FL.RATE["carr"]
            if ks[0] <= kk <= ks[-1] and not FL.daynotch(np.array([f]))[0] and kk not in sweep: sweep.append(kk); break
    clocks = [("carr", 1000), ("carr", 300), ("pmode", 4)] + [("carr", s) for s in sweep if s not in (1000, 300)]
    AMPS = [0.03, 0.01, 0.003]; rng = np.random.default_rng(20261015)
    jobs = [("v", "group", c, k, A, rng.uniform(0, 2 * np.pi)) for c, k in clocks for A in AMPS for _ in range(5)]
    with Pool(32) as pool: R = pool.map(job, jobs, chunksize=1)
    agg = {}
    for key, p in R: agg.setdefault(key, []).append(p)
    with open(os.path.expanduser("~/d13/runs/D13_injections_below_grid.txt"), "w") as f:
        f.write("D13 SUPPLEMENTARY (not registered): Fe II velocity group below the registered grid; threshold 1.58e-10; 5 phases\n")
        for c, k in clocks:
            per = (24 / (k * FL.RATE[c]) if c != "pmode" else None)
            rec = [sum(p < THR for p in agg[("v", "group", c, k, A)]) for A in AMPS]
            f.write(f"  vel group {c:5s} k={k:5d} {('%.2f h' % per) if per else 'p-mode':8s} recovered {'/'.join(map(str, rec))} of 5 at {AMPS} m/s\n")
    print(open(os.path.expanduser("~/d13/runs/D13_injections_below_grid.txt")).read())
