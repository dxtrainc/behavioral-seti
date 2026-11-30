#!/usr/bin/env python3
"""D7 synthetic test bed (no real EVE data): a PREP directory in the d7_fold.py layout. 1-min samples for DAYS days from 2011-01-01,
Y ~ N(0,1) per bin (float16), MEGS-B-like used bins (33.33-106 nm), clock phases from mean rates. Planted: key A (strong) and key B
(weak) as amp * W_key(bin) * square wave on Carrington k = 128 (5.11 h), so the despread of that key carries the square wave.
Writes PREP/{t,Y,used,base_*}.npy, KEYS npz (all real chip keys for the band + NR random keys), truth.json.
Usage: d7_synth.py PREP KEYS.npz [DAYS] [NR]"""
import os, sys, json, math, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import d7_keys as K
PREP, KEYS = sys.argv[1], sys.argv[2]; DAYS = int(sys.argv[3]) if len(sys.argv) > 3 else 365; NR = int(sys.argv[4]) if len(sys.argv) > 4 else 200
LO = float(sys.argv[5]) if len(sys.argv) > 5 else 33.33                       # short-wavelength edge of the used band (6.0 = MEGS-A era)
os.makedirs(PREP, exist_ok=True)
lam = 3.01 + 0.02 * np.arange(5200); used = (lam >= LO) & (lam <= 106.0); ui = np.flatnonzero(used)
names, fams, W, xtop = K.build(lam, used); specs = K.chip_specs(xtop); R = K.random_keys(lam, used, specs, n=NR, seed=7)
np.savez(KEYS, W=W.astype(np.float32), R=R.astype(np.float32), names=np.array(names), fams=np.array(fams))
T = DAYS * 1440; t = 365.0 + np.arange(T) / 1440.0; np.save(f"{PREP}/t.npy", t); np.save(f"{PREP}/used.npy", used)
W_CARR, W_EQ, W_CORE = 14.1844, 14.713, 430e-9 * 86400 * 360
RATE = {"carr": 1 / 27.2753, "eq": (W_EQ - 0.9856) / 360, "core": (W_CORE - 0.9856) / 360, "carrS": W_CARR / 360, "eqS": W_EQ / 360, "coreS": W_CORE / 360}
for c, r in RATE.items(): np.save(f"{PREP}/base_{c}.npy", t * r + 0.137)
iA = names.index("F6 Legendre p=53 w=1/64 shift=7"); iB = names.index("F8 pi w=1/32"); iC = names.index("F6 Legendre p=61 w=1/64 shift=0")
sq = np.sign(np.sin(2 * math.pi * 128 * (t * RATE["carr"] + 0.137) + 0.4)).astype(np.float32)
# amplitudes in units of the key's own norm: despread SNR per sample = amp*||W||; choose so the fold SNR is large (A) / marginal (B)
nA, nB = np.linalg.norm(W[iA]), np.linalg.norm(W[iB]); ampA = 0.02 / nA; ampB = 0.004 / nB
sn = np.sin(2 * math.pi * 200 * (t * RATE["eq"] + 0.137) + 1.1).astype(np.float32); ampC = 0.015 / np.linalg.norm(W[iC])   # C: pure sinusoid, eq k = 200
Y = np.lib.format.open_memmap(f"{PREP}/Yu.npy", mode="w+", dtype=np.float16, shape=(T, len(ui))); rng = np.random.default_rng(3)   # used bins only
for r0 in range(0, T, 65536):
    n = min(65536, T - r0); blk = rng.standard_normal((n, len(ui))).astype(np.float32)
    blk += np.outer(sq[r0:r0 + n], (ampA * W[iA] + ampB * W[iB])[ui]).astype(np.float32); blk += np.outer(sn[r0:r0 + n], (ampC * W[iC])[ui]).astype(np.float32)
    Y[r0:r0 + n] = blk.astype(np.float16)
Y.flush()
json.dump(dict(days=DAYS, T=T, nkeys=len(W), nrandom=NR, keyA=names[iA], idxA=iA, snrA_per_sample=0.02, keyB=names[iB], idxB=iB,
               snrB_per_sample=0.004, clock="carr", k=128, keyC=names[iC], idxC=iC, clockC="eq", kC=200, snrC_per_sample=0.015, formC="sine"), open(f"{PREP}/truth.json", "w"), indent=1)
print(f"synthetic PREP {PREP}: T {T}, used bins {used.sum()}, keys {len(W)} real ({dict(zip(*np.unique(fams, return_counts=True)))}) + {NR} random; A={names[iA]} (#{iA}), B={names[iB]} (#{iB})")
