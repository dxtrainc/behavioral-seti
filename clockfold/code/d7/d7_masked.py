#!/usr/bin/env python3
"""MASKED_CANDIDATE_PREREG applied to d7_fold2.py output: every saved masked true test (p < 1e-6, removed by a wrong-rate line, not a
notch) with p below THRESHOLD is reported; rule 2 = p <= 1e-3 x strongest masking line; Amendment 1 family = odd-multiple (3k, 5k,
7k) p < 1e-4. (Sidelobe clause and the peak-frequency rule: applied to the survivors, separately.) Usage: d7_masked.py OUTDIR THRESHOLD"""
import sys, glob, numpy as np
OUT, THR = sys.argv[1], float(sys.argv[2]); rows = []
for f in sorted(glob.glob(f"{OUT}/chunk_*.npz")):
    z = np.load(f, allow_pickle=True); rows += [tuple(r) for r in z["masked"]]
rows = [r for r in rows if r[4] < THR]; print(f"masked true tests with p < {THR:.2e}: {len(rows)}")
for key, c, k, f, p, pl, pf in sorted(rows, key=lambda r: r[4])[:20]:
    r2 = p <= 1e-3 * pl; fam = pf < 1e-4
    print(f"  key #{key} {c} k={k} f={f:.5f} p {p:.2e}  line {pl:.2e}{' RULE2' if r2 else ''}  family {pf:.2e}{' FAMILY' if fam else ''}"
          f"{'  -> masked candidate' if (r2 or fam) else '  -> peak rule needed'}")
