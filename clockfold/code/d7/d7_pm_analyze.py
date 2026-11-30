#!/usr/bin/env python3
"""Summarise d7_pmode.py chunks: null check, Bonferroni over real keys x counted tests, LOO minima, random keys, masked list,
planted keys (--inj spec as given to d7_pmode). Usage: d7_pm_analyze.py OUTDIR [--inj "key,k,amp,seed;..."] [--thr P]"""
import sys, glob, numpy as np
O = sys.argv[1]; arg = lambda n: sys.argv[sys.argv.index(n) + 1] if n in sys.argv else None
Z = [np.load(f, allow_pickle=True) for f in sorted(glob.glob(f"{O}/pm_chunk_*.npz"))]
NREAL = int(Z[0]["nreal"]); keys = np.concatenate([np.arange(int(z["k0"]), int(z["k1"])) for z in Z]); real = keys < NREAL
minp = np.concatenate([z["minp"] for z in Z]); ncnt = np.concatenate([z["ncnt"] for z in Z]); total = sum(int(z["total"]) for z in Z)
below = sum(z["below"] for z in Z); loo = np.min(np.stack([z["loo"] for z in Z]), 0)
thr = float(arg("--thr")) if arg("--thr") else 0.01 / max(int(ncnt[real].sum()), 1)
print(f"{len(Z)} chunks; keys {real.sum()} real + {(~real).sum()} random; counted tests {total}; masked fraction {float(Z[0]['maskfrac']):.3f}; "
      f"null check p<0.01 {below[0] / total:.3%}, p<1e-3 {below[1] / total:.4%}")
print(f"threshold {thr:.2e}; LOO wrong-clock minima (lowest 5) {np.sort(loo)[:5]}; wrong clocks below threshold {(loo < thr).sum()}/40")
print(f"real keys: lowest min p {np.sort(minp[real])[:5]}; below threshold {(minp[real] < thr).sum()}")
if (~real).any(): print(f"random keys: lowest {np.sort(minp[~real])[:3]}; below threshold {(minp[~real] < thr).sum()}/{(~real).sum()}")
M = [r for z in Z for r in z["masked"]]
print(f"masked strong tests: {len(M)}" + "".join(f"\n  key #{r[0]} k={r[2]} f={r[3]:.3f} c/d p {r[4]:.2e} line {r[5]:.2e} family {r[6]:.2e}" for r in M[:8]))
rk1 = np.concatenate([z["rk1"] for z in Z]); print(f"k=1 (oscillation, not counted): median power ratio {np.median(rk1):.2f}, max {rk1.max():.1f}")
if arg("--inj"):
    pt = np.concatenate([z["ptrue"] for z in Z]); fp = np.concatenate([z["famp"] for z in Z]); KS = np.arange(1, 23)
    for x in arg("--inj").split(";"):
        ki, k, amp, _ = x.split(","); ki = int(ki); k = int(float(k)); i = np.flatnonzero(keys == ki)
        if not len(i): print(f"planted key #{ki} not in these chunks"); continue
        i = i[0]; row = pt[i]; best = np.argsort(row)[:3]
        print(f"planted key #{ki} k={k} amp {amp}: p at k={k} {row[k - 1]:.2e} (family {fp[i, k - 1]:.2e}); counted min p {minp[i]:.2e} at k={int(Z[0]['argk'][0]) if False else ''}"
              f"; strongest k {[(int(KS[j]), f'{row[j]:.1e}') for j in best]}; {'DETECTED' if minp[i] < thr else 'not detected'}")
    others = real & ~np.isin(keys, [int(x.split(",")[0]) for x in arg("--inj").split(";")])
    print(f"unplanted real keys below threshold: {(minp[others] < thr).sum()}/{others.sum()}")
