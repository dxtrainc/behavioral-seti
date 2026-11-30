#!/usr/bin/env python3
"""Check an engine output dir from the prep test: planted keys' rotation (per clock) and p-mode (per k) p, others' null fractions.
Usage: d7_prep_check.py OUT KA KP"""
import sys, glob, numpy as np
O, KA, KP = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); CLK = ["carr", "eq", "core", "carrS", "eqS", "coreS"]
R = [np.load(f, allow_pickle=True) for f in sorted(glob.glob(f"{O}/chunk_*.npz"))]; P = [np.load(f, allow_pickle=True) for f in sorted(glob.glob(f"{O}/pm_chunk_*.npz"))]
for lab, Z in (("rotation", R), ("p-mode", P)):
    if not Z: print(lab, "no chunks"); continue
    keys = np.concatenate([np.arange(int(z["k0"]), int(z["k1"])) for z in Z]); minp = np.concatenate([np.atleast_2d(z["minp"].T).T for z in Z])
    tot = sum(int(z["total"]) for z in Z); bl = sum(z["below"] for z in Z)
    print(f"{lab}: keys {keys.min()}-{keys.max()} ({len(keys)}); counted {tot}; p<0.01 {bl[0] / tot:.3%}, p<1e-3 {bl[1] / tot:.4%}")
    for k in (KA, KP):
        i = np.flatnonzero(keys == k)
        if not len(i): continue
        i = i[0]
        if lab == "rotation":
            ak = np.concatenate([z["argk"] for z in Z])[i]; print(f"  key #{k}: min p per clock " + ", ".join(f"{c} {minp[i, j]:.1e} (k={ak[j]})" for j, c in enumerate(CLK)))
        else:
            pt = np.concatenate([z["ptrue"] for z in Z])[i]; print(f"  key #{k}: p-mode p by k " + " ".join(f"{kk}:{pt[kk - 1]:.0e}" for kk in range(1, 9)) + f" ... min counted {minp[i].min():.1e}")
    o = ~np.isin(keys, [KA, KP]); print(f"  other keys: lowest min p {np.sort(minp[o].min(1) if minp.ndim > 1 else minp[o])[:3]}")
M = [r for z in R for r in z["masked"] if int(r[0]) in (KA, KP)]
print("planted masked strong (rotation):", [(int(r[0]), r[1], int(r[2]), f"{float(r[4]):.1e}", f"line {float(r[5]):.1e}", f"fam {float(r[6]):.1e}") for r in M][:4])
