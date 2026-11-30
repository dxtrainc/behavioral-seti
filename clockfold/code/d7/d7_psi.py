#!/usr/bin/env python3
"""D7 p-mode clock phase at the series' sample times (Test 20 definition, fold_norp_pmode.golf_full unchanged):
psi = GOLF MEAN-channel 2.4-3.9 mHz analytic phase (cycles); pok = inside GOLF and not within 15 min of a gap in MEAN/PM1/PM2.
Usage: d7_psi.py T.npy OUTDIR   (T in days since 2010-01-01; writes OUTDIR/psi.npy, OUTDIR/pok.npy)"""
import os, sys, numpy as np, warnings; warnings.filterwarnings("ignore")
TF, OD = sys.argv[1:3]; sys.argv = ["fold_norp_pmode.py", os.path.expanduser("~/radio/red"), "1"]
sys.path.insert(0, os.path.expanduser("~/radio")); import fold_norp_pmode as F
t = np.load(TF); tg, phm, gm = F.golf_full("MEAN"); _, _, g1 = F.golf_full("PM1"); _, _, g2 = F.golf_full("PM2"); gp = gm | g1 | g2
idx = np.clip(np.round((t - tg[0]) * 86400 / F.DTG).astype(np.int64), 0, len(tg) - 1)
psi = np.interp(t, tg, phm); pok = (t >= tg[0]) & (t <= tg[-1]) & ~gp[idx]
np.save(f"{OD}/psi.npy", psi); np.save(f"{OD}/pok.npy", pok)
ok = np.flatnonzero(pok); P = (t[ok[-1]] - t[ok[0]]) * 86400 / (psi[ok[-1]] - psi[ok[0]])
print(f"samples {len(t)}, p-mode clock valid {pok.mean():.3f}; {psi[ok[-1]] - psi[ok[0]]:.0f} cycles, mean period {P:.1f} s")
