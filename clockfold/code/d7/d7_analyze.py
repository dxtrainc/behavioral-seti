#!/usr/bin/env python3
"""Merge d7_fold.py chunk outputs (OUTDIR/chunk_*.npz) and report: tests counted, null-check fractions, per-key minimum p (real and
random keys), leave-one-out wrong-rate minima, Bonferroni over (real keys x counted tests). With --truth PREP/truth.json (synthetic
test only) also the planted keys' recovery. Usage: d7_analyze.py OUTDIR [--truth TRUTH.json] [--keys KEYS.npz]"""
import sys, glob, json, numpy as np
OUT = sys.argv[1]; TR = sys.argv[sys.argv.index("--truth") + 1] if "--truth" in sys.argv else None
KN = sys.argv[sys.argv.index("--keys") + 1] if "--keys" in sys.argv else None
CLK = ["carr", "eq", "core", "carrS", "eqS", "coreS"]
fs = sorted(glob.glob(f"{OUT}/chunk_*.npz")); rows = {}; below = np.zeros(2); total = 0; loo = np.ones(40); NREAL = None
for f in fs:
    z = np.load(f); NREAL = int(z["nreal"]); below += z["below"]; total += int(z["total"]); loo = np.minimum(loo, z["loo"])
    for i, k in enumerate(range(int(z["k0"]), int(z["k1"]))): rows[k] = (z["minp"][i], z["argk"][i], int(z["ncnt"][i]))
ks = sorted(rows); real = [k for k in ks if k < NREAL]; rnd = [k for k in ks if k >= NREAL]
ncnt_real = sum(rows[k][2] for k in real); bonf = float(sys.argv[sys.argv.index("--thr") + 1]) if "--thr" in sys.argv else (0.01 / ncnt_real if ncnt_real else float("nan"))   # random-only runs: pass --thr
print(f"{len(fs)} chunks; keys {len(real)} real + {len(rnd)} random; counted tests {total} (real keys {ncnt_real}); "
      f"null check: p<0.01 {100*below[0]/max(total,1):.3f}% (1%), p<1e-3 {100*below[1]/max(total,1):.4f}% (0.1%)")
print(f"Bonferroni (real keys x counted tests, partial set): {bonf:.2e}; leave-one-out wrong-rate minima (lowest 5): {np.sort(loo)[:5]}")
mr = np.array([rows[k][0].min() for k in real]); print(f"real-key minimum p: lowest {np.sort(mr)[:5]}")
if rnd:
    mx = np.array([rows[k][0].min() for k in rnd]); print(f"random-key minimum p: lowest {np.sort(mx)[:3]}; below Bonferroni {int((mx < bonf).sum())}/{len(rnd)}")
if TR:
    tr = json.load(open(TR))
    for lab in ("A", "B"):
        k = tr[f"idx{lab}"]
        if k in rows:
            mp, ak, nc = rows[k]; ci = int(np.argmin(mp))
            print(f"planted {lab} ({tr[f'key{lab}']}, key #{k}): min p {mp.min():.2e} on {CLK[ci]} k={ak[ci]} (planted carr k={tr['k']}); carr min p {mp[0]:.2e} at k={ak[0]}")
    others = np.array([rows[k][0].min() for k in real if k not in (tr["idxA"], tr["idxB"])])
    print(f"unplanted real keys: {len(others)}, median min p {np.median(others):.3f}, lowest {others.min():.2e}")
