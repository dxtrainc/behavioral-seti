#!/usr/bin/env python3
"""Test bed for d7_char.py (no real file): writes 3 synthetic EVS days (d7_evs.write_synthetic) for year 2011 under DIR/2011/DDD,
with known flags: day 1 clean; day 2 MEGS-B missing for half the minutes; day 3 SC_FLAGS set for 100 minutes and bins < 20 nm bad.
Usage: d7_char_test.py DIR"""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import d7_evs
DIR = sys.argv[1]; lam = 3.01 + 0.02 * np.arange(5200); rng = np.random.default_rng(1)
for i, doy in enumerate((10, 11, 12)):
    n = 1440; sod = np.arange(n) * 60.0 + 30; tai = 1.6e9 + doy * 86400 + sod; ydoy = np.full(n, 2011000 + doy)
    irr = (1e-4 * np.exp(-lam / 40))[None, :] * np.exp(0.01 * rng.standard_normal((n, 5200)))
    flags = np.zeros(n, np.int32); scf = np.zeros(n, np.int32); bf = np.zeros((n, 5200), np.int32)
    if i == 1: flags[: n // 2] |= 2; irr[: n // 2, lam > 37] = -1.0; bf[: n // 2, lam > 37] = 255
    if i == 2: scf[:100] = 1; irr[:, lam < 20] = -1.0; bf[:, lam < 20] = 255
    os.makedirs(f"{DIR}/2011/{doy:03d}", exist_ok=True)
    d7_evs.write_synthetic(f"{DIR}/2011/{doy:03d}/EVS_L2B_2011{doy:03d}_008_01.fit.gz", lam, tai, ydoy, sod, irr.astype(np.float32), flags=flags, sc_flags=scf, bin_flags=bf)
print("wrote 3 synthetic days; expected: minutes 4320, MEGS-B missing 720 (day 2), SC flagged 100 (day 3); bins < 20 nm good on 2/3 days; > 37 nm good 3600/4320 of minutes")
