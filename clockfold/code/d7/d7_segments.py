#!/usr/bin/env python3
"""D7 Amendment 3 (draft) segment bin sets from the clock-free characterisation (runs/char_YYYY.npz; no spectrum, clock or key):
A = MEGS-A band 5.81..33.33 nm, bins good >= 90% of minutes 2010-2013; B = MEGS-B band 33.33..106 nm, bins good >= 90% of the
minutes with MEGS-B on, 2010-2013 + 2015-2026. Builds each segment's key set (d7_keys.build, zero-sum over that segment's bins)
and its 2,000 matched random keys; writes ~/d7/d7_segments.npz + keys_A.npz / keys_B.npz and prints counts + sha256."""
import os, sys, hashlib, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import d7_keys as K
R = os.path.expanduser("~/slurm/d7/runs"); O = os.path.expanduser("~/d7")
Z = {y: np.load(f"{R}/char_{y}.npz") for y in range(2010, 2027)}; lam = Z[2011]["lam"]
gA = sum(Z[y]["good"] for y in range(2010, 2014)) / sum(int(Z[y]["nmin"]) for y in range(2010, 2014))
yb = [y for y in range(2010, 2027) if y != 2014]
gB = sum(Z[y]["good"] for y in yb) / sum(Z[y]["days"][:, 1].sum() - Z[y]["days"][:, 2].sum() for y in yb)
uA = (lam >= 5.80) & (lam < 33.33) & (gA >= 0.9); uB = (lam >= 33.33) & (lam <= 106.0) & (gB >= 0.9)
np.savez(f"{O}/d7_segments.npz", lam=lam, usedA=uA, usedB=uB, goodA=gA, goodB=gB)
for s, u in (("A", uA), ("B", uB)):
    names, fams, W, xtop = K.build(lam, u); specs = K.chip_specs(xtop); Rk = K.random_keys(lam, u, specs, n=2000, seed=7)
    np.savez(f"{O}/keys_{s}.npz", W=W.astype(np.float32), R=Rk.astype(np.float32), names=np.array(names), fams=np.array(fams))
    fc = dict(zip(*np.unique(fams, return_counts=True)))
    print(f"segment {s}: bins {u.sum()} ({lam[u].min():.2f}-{lam[u].max():.2f} nm, x {91.1267 / lam[u].max():.3f}-{91.1267 / lam[u].min():.3f}); "
          f"keys {len(W)} {fc}; random {len(Rk)}")
for f in ("d7_segments.npz", "keys_A.npz", "keys_B.npz"):
    print(f, hashlib.sha256(open(f"{O}/{f}", "rb").read()).hexdigest())
