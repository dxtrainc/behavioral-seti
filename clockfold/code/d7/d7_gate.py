#!/usr/bin/env python3
"""D7 DRY-RUN GATE (D7_PREREG DRY RUN; Amendment 3 (6)) from merged-engine outputs (chunk_* rotation, pm_chunk_* p-mode).
Aggregates ONLY: null fractions (gate 0.5-2% at p < 0.01), wrong clocks whose leave-one-out minimum crosses the threshold
(gate <= 1 of 40, rotation and p-mode separately), random-key rate (best test over all seven clocks crossing; gate <= 2.5%),
and the fraction below 1e-3 (kept as the background-gate reference). THRESHOLD = 0.01 / (real keys x counted tests) summed
over every output dir given (both segments, all clocks). Usage: d7_gate.py OUTDIR [OUTDIR ...] [--extra-tests N]"""
import sys, glob, numpy as np
dirs = [a for a in sys.argv[1:] if not a.startswith("--")]; ex = int(sys.argv[sys.argv.index("--extra-tests") + 1]) if "--extra-tests" in sys.argv else 0
L = {}
for d in dirs:
    R = [np.load(f, allow_pickle=True) for f in sorted(glob.glob(f"{d}/chunk_*.npz"))]; P = [np.load(f, allow_pickle=True) for f in sorted(glob.glob(f"{d}/pm_chunk_*.npz"))]
    L[d] = (R, P)
def real_mask(Z): return np.concatenate([np.arange(int(z["k0"]), int(z["k1"])) < int(z["nreal"]) for z in Z])
ncount = ex
for d, (R, P) in L.items():
    for Z in (R, P):
        if Z: ncount += int(sum((z["ncnt"] * (np.arange(int(z["k0"]), int(z["k1"])) < int(z["nreal"]))).sum() for z in Z))
thr = 0.01 / max(ncount, 1); print(f"THRESHOLD 0.01 / {ncount:,} real-key counted tests = {thr:.3e}" + (f" (incl. {ex:,} extra)" if ex else ""))
ok_all = True
for d, (R, P) in L.items():
    print(f"== {d}: rotation chunks {len(R)}, p-mode chunks {len(P)}")
    best = {}
    for lab, Z in (("rotation", R), ("p-mode", P)):
        if not Z: continue
        tot = sum(int(z["total"]) for z in Z); bl = sum(z["below"] for z in Z); f2 = bl[0] / tot
        loo = np.min(np.stack([z["loo"] for z in Z]), 0); nw = int((loo < thr).sum())
        keys = np.concatenate([np.arange(int(z["k0"]), int(z["k1"])) for z in Z]); mp = np.concatenate([np.atleast_2d(np.asarray(z["minp"], float).T).T for z in Z]).min(1)
        for k, v in zip(keys, mp): best[k] = min(best.get(k, 1.0), v)
        g1 = 0.005 <= f2 <= 0.02; g2 = nw <= 1; ok_all &= g1 and g2
        print(f"  {lab:8s}: counted {tot:,}; p<0.01 {f2:.3%} [{'PASS' if g1 else 'FAIL'} 0.5-2%]; p<1e-3 {bl[1] / tot:.4%} (background reference); "
              f"wrong clocks below threshold {nw}/40 [{'PASS' if g2 else 'FAIL'}]; lowest LOO {np.sort(loo)[:2]}")
    nreal = int((R or P)[0]["nreal"]); k = np.array(sorted(best)); v = np.array([best[i] for i in k]); rnd = k >= nreal
    if rnd.any():
        fr = float(np.mean(v[rnd] < thr)); g3 = fr <= 0.025; ok_all &= g3
        print(f"  random keys: {rnd.sum()}; best test crossing {int((v[rnd] < thr).sum())} ({fr:.2%}) [{'PASS' if g3 else 'FAIL'} <= 2.5%]; lowest {np.sort(v[rnd])[:2]}")
    print(f"  real keys crossing in this (dry) run: {int((v[~rnd] < thr).sum())} of {(~rnd).sum()}")
print("DRY-RUN GATE:", "PASS" if ok_all else "FAIL")
