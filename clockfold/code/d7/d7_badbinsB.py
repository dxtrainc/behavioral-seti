#!/usr/bin/env python3
"""Clock-free, key-free characterisation of segment-B bin flags (for a possible Amendment 4; reads FLAGS/SC_FLAGS/BIN_FLAGS/irr>0
only): for MEGS-B-on, SC-clear minutes, bad segment-B bins per minute, per-bin bad fractions, and minutes / days (>= 60 min) kept
under alternative minute rules. Usage: d7_badbinsB.py [workers]"""
import os, sys, glob, numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import d7_evs
U = np.load(os.path.expanduser("~/d7/d7_segments.npz"))["usedB"]; UI = np.flatnonzero(U); lam = 3.01 + 0.02 * np.arange(5200)
def one(f):
    z = d7_evs.read_evs(f); on = ((z["flags"] & 2) == 0) & z["sc_clear"]; return np.packbits(~z["good"][on][:, UI], axis=1)
fs = sorted(glob.glob(os.path.expanduser("~/d7/data/20??/???/EVS_L2B_*.fit.gz")))
with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 24) as p: R = p.map(one, fs, chunksize=4)
day = np.concatenate([np.full(len(r), i) for i, r in enumerate(R)]); B = np.unpackbits(np.concatenate(R), axis=1)[:, :len(UI)].astype(bool); N = len(B)
nb = B.sum(1); fb = B.mean(0)
print(f"MEGS-B-on, SC-clear minutes: {N:,} on {len(np.unique(day))} days; bad bins per minute: 0 in {np.mean(nb == 0):.1%}, <=5 {np.mean(nb <= 5):.1%}, "
      f"<=15 {np.mean(nb <= 15):.1%}, <=75 {np.mean(nb <= 75):.1%}; median {np.median(nb):.0f}, 90th pct {np.percentile(nb, 90):.0f}")
print(f"per-bin bad fraction: median {np.median(fb):.4f}, max {fb.max():.3f}; bins bad > 10%: {(fb > 0.1).sum()}, > 5%: {(fb > 0.05).sum()}, > 1%: {(fb > 0.01).sum()}, > 0.1%: {(fb > 0.001).sum()}")
o = np.argsort(-fb); print("worst bins (nm, bad fraction):", [(round(float(lam[UI[i]]), 2), round(float(fb[i]), 3)) for i in o[:12]])
def report(lab, keep_min, nbins):
    k = np.bincount(day[keep_min], minlength=len(R)); dk = k >= 60; print(f"  {lab:42s}: bins {nbins:5d}; minutes kept {k[dk].sum():9,} ({k[dk].sum() / N:5.1%}); days kept {dk.sum():5d}")
print("minute rules (then days with < 60 kept minutes dropped):")
report("SEALED: all 1,506 bins good", nb == 0, len(UI))
for th in (0.05, 0.01, 0.001):
    sel = fb <= th; report(f"bin set = bins bad <= {th:g}; all of them good", ~B[:, sel].any(1), int(sel.sum()))
for m in (5, 15, 75):
    report(f"all 1,506 bins; <= {m} bad bins (set to 0)", nb <= m, len(UI))
# correlation of bad bins: are bad bins clustered (whole ranges) or scattered?
bad_min = B[nb > 0]; runs = np.diff(np.concatenate([np.zeros((len(bad_min), 1), bool), bad_min], 1).astype(np.int8), axis=1) == 1
print(f"in minutes with >= 1 bad bin: median bad bins {np.median(nb[nb > 0]):.0f}, median contiguous bad runs {np.median(runs.sum(1)):.0f}")
