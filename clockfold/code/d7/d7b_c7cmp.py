#!/usr/bin/env python3
"""D7b engine-change test: compare synthetic runs without / with C7 (comb line planted at FCOMB c/d; key KR planted at carr k=128).
Usage: d7b_c7cmp.py OUT_OFF OUT_ON FCOMB KR"""
import sys, glob, numpy as np
W_CARR, W_EQ, W_CORE = 14.1844, 14.713, 430e-9 * 86400 * 360
R = {"carr": 1 / 27.2753, "eq": (W_EQ - 0.9856) / 360, "core": (W_CORE - 0.9856) / 360, "carrS": W_CARR / 360, "eqS": W_EQ / 360, "coreS": W_CORE / 360}
FC, KR = float(sys.argv[3]), int(sys.argv[4])
for lab, d in (("C7 off", sys.argv[1]), ("C7 on ", sys.argv[2])):
    Z = [np.load(f, allow_pickle=True) for f in sorted(glob.glob(d + "/chunk_*.npz"))]
    mp = np.concatenate([z["minp"] for z in Z]); ak = np.concatenate([z["argk"] for z in Z]); loo = np.min(np.stack([z["loo"] for z in Z]), 0)
    tot = sum(int(z["total"]) for z in Z); bl = sum(z["below"] for z in Z); M = [r for z in Z for r in z["masked"]]
    near = sum(1 for i in range(mp.shape[0]) for j, c in enumerate(R) if mp[i, j] < 1e-10 and abs(ak[i, j] * R[c] - FC) < 0.01)
    mc = sum(1 for r in M if abs(float(r[3]) - FC) < 0.01)
    k100 = [(int(r[2]), float(r[4]), float(r[5])) for r in M if int(r[0]) == KR and r[1] == "carr" and int(r[2]) == 128]
    print(f"{lab}: counted {tot:,}; p<0.01 {bl[0] / tot:.3%}, p<1e-3 {bl[1] / tot:.4%}; wrong clocks LOO<1e-10 {int((loo < 1e-10).sum())}/40 (lowest {loo.min():.1e}); "
          f"counted keys with p<1e-10 at the comb {near}; masked strong tests at the comb {mc}; key #{KR}: carr counted min {mp[KR, 0]:.1e} (k={ak[KR, 0]}), "
          f"carr k=128 masked entry {k100}")
