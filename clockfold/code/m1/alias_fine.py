"""Post-hoc (not registered): sampling-comb alias exposure in the 2.5-deg AIA cell search (sdo/fold_fine.py, combfine1700).
Window = all-ones on each cell's own kept samples; exposed = window test p < 1e-6 at a tested harmonic."""
import sys, os, json, importlib.util, numpy as np
from multiprocessing import Pool
os.chdir(os.path.expanduser("~/sdo")); sys.argv = ["fold_fine.py", "combfine1700", "1"]
spec = importlib.util.spec_from_file_location("m", "fold_fine.py"); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
cad = np.diff(m.t) * 1440; print("frames", m.N, "cadence min: median %.3f; share within 1 s of median %.3f" % (np.median(cad), np.mean(np.abs(cad - np.median(cad)) < 1 / 60)), flush=True)
LISTED = [(41, 136), (43, 53), (38, 59), (38, 89), (38, 30), (41, 123), (41, 115)]
rng = np.random.default_rng(5); RAND = [(int(i), int(j)) for i, j in zip(rng.integers(0, m.NLAT, 60), rng.integers(0, m.NLON, 60))]
def job(ij):
    i, j = ij; pr = m.prep(i, j)
    if pr is None: return ij, None
    g, y = pr; one = np.ones_like(y); out = dict(mean=float(y.mean()), sd=float(y.std()), n=int(len(y)), true=[], wrong=[])
    for ci, c in enumerate(m.CLK):
        b = m.base_for(c, g, i)
        for si, s in enumerate(m.SC):
            Pw, Phi = m.spectrum(one, b * s); _, pw = m.ptests(Pw, Phi); ex = np.flatnonzero(pw < 1e-6)
            if not len(ex): continue
            Pd, _ = m.spectrum(y, b * s); _, pd = m.ptests(Pd, Phi)
            rows = [(c, float(s), int(m.KS[q]), float(pw[q]), float(pd[q])) for q in ex]
            (out["true"] if si == 0 else out["wrong"]).extend(rows)
    return ij, out
if __name__ == "__main__":
    with Pool(24) as p: R = dict((tuple(k), v) for k, v in p.map(job, LISTED + RAND))
    json.dump({f"{k[0]},{k[1]}": v for k, v in R.items()}, open(os.path.expanduser("~/m1/alias/fine.json"), "w"))
    for k in LISTED + RAND[:0]:
        v = R[k]
        if v is None: print(k, "no data"); continue
        print(f"cell lat {m.lat_of(k[0]):+.2f} lon {(360/m.NLON)*(k[1]+.5):.2f}: mean {v['mean']:+.2e} sd {v['sd']:.2e}; TRUE exposed",
              [(c, kk, "%.0e" % pw, "%.1e" % pd) for c, s, kk, pw, pd in v["true"]][:8])
    V = [v for v in R.values() if v]; nT = sum(len(v["true"]) for v in V)
    wc = {}
    for v in V:
        for c, s, kk, pw, pd in v["wrong"]: wc.setdefault(s, []).append(pd)
    print(f"{len(V)} cells: true-clock exposed tests {nT}; true exposed with data p < 1e-6: {sum(1 for v in V for r in v['true'] if r[4] < 1e-6)}")
    print(f"wrong clocks with any exposed test: {len(wc)}/40; with an exposed data p < 1e-9 in some cell: {sum(1 for s, L in wc.items() if min(L) < 1e-9)}; "
          f"min data p at wrong exposed {min(min(L) for L in wc.values()) if wc else float('nan'):.1e}")
    allc = sorted({(r[0], r[2]) for v in V for r in v['true']}); print("true exposed (clock, k) set:", allc[:30])
