#!/usr/bin/env python3
"""D7 Amendment 4 (draft): segment B bin set without the 33.33 nm MEGS-A/MEGS-B boundary bin (bad in 75% of MEGS-B-on minutes,
d7_badbinsB.py), and its keys rebuilt (d7_keys.build, zero-sum over the new set) + 2,000 matched random keys (seed 7, as before).
Writes ~/d7/d7_segments_a4.npz (usedA unchanged, usedB = new set) and ~/d7/keys_B_a4.npz; the sealed files are not touched."""
import os, sys, hashlib, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import d7_keys as K
O = os.path.expanduser("~/d7"); S0 = np.load(f"{O}/d7_segments.npz"); lam = S0["lam"]
uB = S0["usedB"].copy(); drop = np.flatnonzero(uB & (np.abs(lam - 33.33) < 0.005)); assert len(drop) == 1, drop; uB[drop] = False
np.savez(f"{O}/d7_segments_a4.npz", lam=lam, usedA=S0["usedA"], usedB=uB, goodA=S0["goodA"], goodB=S0["goodB"], dropped_bin_nm=lam[drop])
names, fams, W, xtop = K.build(lam, uB); specs = K.chip_specs(xtop); Rk = K.random_keys(lam, uB, specs, n=2000, seed=7)
np.savez(f"{O}/keys_B_a4.npz", W=W.astype(np.float32), R=Rk.astype(np.float32), names=np.array(names), fams=np.array(fams))
print(f"segment B (A4): bins {uB.sum()} ({lam[uB].min():.2f}-{lam[uB].max():.2f} nm), dropped {lam[drop]} nm; keys {len(W)} {dict(zip(*np.unique(fams, return_counts=True)))}; random {len(Rk)}")
for f in ("d7_segments_a4.npz", "keys_B_a4.npz"): print(f, hashlib.sha256(open(f"{O}/{f}", "rb").read()).hexdigest())
