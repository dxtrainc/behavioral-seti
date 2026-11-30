#!/usr/bin/env python3
"""Compare a merged-engine output dir with the separate rotation (chunk_*) and p-mode (pm_chunk_*) runs. Usage: d7_cmp.py NEW ROT PM"""
import sys, glob, os, numpy as np
N, R, P = sys.argv[1:4]
def cat(d, pat, key): return np.concatenate([np.load(f, allow_pickle=True)[key] for f in sorted(glob.glob(f"{d}/{pat}"))])
for lab, d0, pat, keys in (("rotation", R, "chunk_*.npz", ("minp", "ncnt")), ("p-mode", P, "pm_chunk_*.npz", ("minp", "ptrue", "ncnt"))):
    for k in keys:
        a, b = cat(N, pat, k).astype(float), cat(d0, pat, k).astype(float)
        if a.shape != b.shape: print(f"{lab} {k}: SHAPE {a.shape} vs {b.shape}"); continue
        la, lb = np.log10(np.maximum(a, 1e-300)), np.log10(np.maximum(b, 1e-300))
        print(f"{lab:8s} {k:6s}: identical {np.mean(a == b):.4f}; max |dlog10| {np.max(np.abs(la - lb)):.2e}; tiny-p agreement (p<1e-6) "
              f"{np.sum((a < 1e-6) & (b < 1e-6))}/{np.sum((a < 1e-6) | (b < 1e-6))}")
    ma, mb = cat(N, pat, "masked"), cat(d0, pat, "masked"); print(f"{lab:8s} masked strong: {len(ma)} vs {len(mb)}")
