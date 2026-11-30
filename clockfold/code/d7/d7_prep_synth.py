#!/usr/bin/env python3
"""Test bed for d7_prep.py (no real file): NDAYS synthetic EVS days from 2011-01-01 under DIR/YYYY/DDD/, segment-A-like:
 smooth spectrum x exp(per-bin noise 1% + common mode 3% + daily trend 5%), occasional 3-min flares (x3 on a random 5% of bins, +5% elsewhere), FLAGS bit 0
 (MEGS-A missing) on 2% of minutes, SC_FLAGS on 2%, one bad segment-A bin on 1%, day 5 with only 30 minutes (to be dropped).
 Planted in log10 irradiance over segment-A bins (zero-sum key pattern W_key): key KA as a square wave on the TRUE Carrington clock
 (k = 128) and key KP as a square wave on the GOLF p-mode clock (k = 4), each at despread SNR 0.02 per sample.
 Writes DIR/truth.json. Usage: d7_prep_synth.py DIR NDAYS KA KP [SNR per sample, default 0.02] [Carrington k, default 128]"""
import os, sys, json, math, datetime as dt, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import d7_evs
sys.path.insert(0, os.path.expanduser("~/radio")); import clocks_true as CT; from carrington import L0_deg
DIR, ND, KA, KP = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); SNR = float(sys.argv[5]) if len(sys.argv) > 5 else 0.02; KCA = int(sys.argv[6]) if len(sys.argv) > 6 else 128
Sg = np.load(os.path.expanduser("~/d7/d7_segments.npz")); lam = Sg["lam"]; u = Sg["usedA"]
W = np.load(os.path.expanduser("~/d7/keys_A.npz"))["W"]; wA = W[KA].astype(np.float64); wP = W[KP].astype(np.float64); del W
SIG = 0.01 / math.log(10)                                                     # per-bin noise in log10 units
ampA = SNR * SIG / np.linalg.norm(wA[u]); ampP = SNR * SIG / np.linalg.norm(wP[u])
argv = sys.argv; sys.argv = ["fold_norp_pmode.py", os.path.expanduser("~/radio/red"), "1"]; import fold_norp_pmode as F; sys.argv = argv
tg, phm, _ = F.golf_full("MEAN")
rng = np.random.default_rng(42); AR = [0.0]; base = 1e-4 * np.exp(-lam / 40.0); t0 = dt.date(2011, 1, 1); E = dt.date(2010, 1, 1)
for di in range(ND):
    d = t0 + dt.timedelta(days=di); n = 30 if di == 5 else 1440; sod = (np.arange(n) * 60.0 + 30.0) if di != 5 else (np.arange(n) * 60.0 + 30.0 + 36000)
    t = (d - E).days + sod / 86400.0
    L0 = L0_deg(t); fr = (-L0 / 360) % 1; phic = fr + np.round(t / 27.2753 - fr)           # same clock code as d7_prep
    sqA = np.sign(np.sin(2 * math.pi * KCA * CT.bases(t, phic)["carr"] + 0.3)); sqP = np.sign(np.sin(2 * math.pi * np.interp(t, tg, phm) / 4 + 0.7))
    ar = np.empty(n); a1 = math.exp(-1.0 / 360.0)                                          # red noise: AR(1), tau 6 h, continuous
    for i in range(n): AR[0] = a1 * AR[0] + math.sqrt(1 - a1 * a1) * rng.standard_normal(); ar[i] = AR[0]
    lg = np.log10(base)[None, :] + SIG * rng.standard_normal((n, 5200)) + 0.03 / math.log(10) * rng.standard_normal(n)[:, None] \
        + 0.05 / math.log(10) * ar[:, None] * (1 + lam / 100)[None, :]                     # wavelength-dependent (survives the common mode)
    lg[:, u] += np.outer(sqA * ampA, wA[u]) + np.outer(sqP * ampP, wP[u])
    fl = rng.random(n) < 0.002
    for i in np.flatnonzero(fl):                                                         # flares: hot-line bins brighten most
        hot = rng.random(5200) < 0.05; lg[i:i + 3, :] += np.where(hot, math.log10(3.0), math.log10(1.05))[None, :]
    irr = (10 ** lg).astype(np.float32); flags = np.where(rng.random(n) < 0.02, 1, 0).astype(np.uint8) | 2   # MEGS-B off (bit 1) always
    scf = np.where(rng.random(n) < 0.02, 32, 0).astype(np.uint8); bf = np.zeros((n, 5200), np.uint8)
    bad = rng.random(n) < 0.01; ub = np.flatnonzero(u); bf[bad, ub[rng.integers(0, len(ub), bad.sum())]] = 255
    bf[:, ~u] = 255; irr[:, ~u] = -1.0
    ydoy = np.full(n, d.year * 1000 + d.timetuple().tm_yday); os.makedirs(f"{DIR}/{d.year}/{d.timetuple().tm_yday:03d}", exist_ok=True)
    d7_evs.write_synthetic(f"{DIR}/{d.year}/{d.timetuple().tm_yday:03d}/EVS_L2B_{d.year}{d.timetuple().tm_yday:03d}_008_01.fit.gz",
                           lam, 1.6e9 + t * 86400, ydoy, sod, irr, flags=flags, sc_flags=scf, bin_flags=bf)
json.dump(dict(days=ND, keyA=KA, clockA="carr", kA=KCA, keyP=KP, clockP="pmode", kP=4, snr=SNR, day_short=str(t0 + dt.timedelta(days=5)),
               expect="minutes ~ (ND-1)*1440 * 0.98 (MEGS-A) * 0.98 (SC) * 0.99 (bad bin); day 5 dropped; clip ~0.03% of a bin's minutes (0.2% flare minutes x 3 min x 5% of bins)"), open(f"{DIR}/truth.json", "w"), indent=1)
print(f"wrote {ND} synthetic days under {DIR}; planted key #{KA} carr k=128, key #{KP} pmode k=4")
