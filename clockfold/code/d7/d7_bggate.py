#!/usr/bin/env python3
"""D7 BACKGROUND GATE (D7_PREREG DECISION, as D12): reads ONLY the aggregate counters (total, below[1e-2, 1e-3]) of a registered
run and its dry run -- never minp, argk, loo, masked lists or per-key values. Gate: the registered fraction below 1e-3 must not
exceed 3x the dry run's, per fold type (rotation, p-mode); if it does, nothing is examined.
Usage: d7_bggate.py REG_OUTDIR DRY_OUTDIR"""
import sys, glob, numpy as np
def agg(d, pat):
    tot, b = 0, np.zeros(2, np.int64)
    for f in sorted(glob.glob(f"{d}/{pat}")):
        with np.load(f, allow_pickle=True) as z: tot += int(z["total"]); b += z["below"]
    return tot, b, len(glob.glob(f"{d}/{pat}"))
ok = True
for lab, pat in (("rotation", "chunk_*.npz"), ("p-mode", "pm_chunk_*.npz")):
    (tr, br, nr), (td, bd, nd) = agg(sys.argv[1], pat), agg(sys.argv[2], pat)
    fr, fd = br / max(tr, 1), bd / max(td, 1); g = fr[1] <= 3 * fd[1]; ok &= g
    print(f"{lab:8s}: registered {nr} chunks, {tr:,} tests: p<1e-2 {fr[0]:.4%}, p<1e-3 {fr[1]:.4%} | dry {nd} chunks: {fd[0]:.4%}, {fd[1]:.4%} | "
          f"ratio at 1e-3 {fr[1] / fd[1]:.2f} [{'PASS' if g else 'FAIL'} <= 3]")
print("BACKGROUND GATE:", "PASS (examination may proceed)" if ok else "FAIL (nothing is examined)")
