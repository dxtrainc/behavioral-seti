#!/usr/bin/env python3
"""D7 SEGMENT B SAMPLING GATE test bed (Amendment 3 (7)): a synthetic PREP with segment B's REAL minute times and clock phases
(t, base_*, psi/pok, psi_dry/pok_dry copied from the real segment-B preparation: clock-free) and synthetic spectra: N(0,1) per
bin (float16, segment-B bins) plus two planted keyed square waves (zero-sum key patterns from keys_B): key KR on the TRUE
Carrington clock (k = 128) and key KP on the GOLF p-mode clock (k = 4), each at despread SNR per sample SNR. Truth -> truth.json.
Usage: d7_synthB.py REALPREP_B KEYS_B OUTPREP KR KP [SNR] [COMB_F_CPD COMB_AMP_PER_BIN]"""
import os, sys, json, math, shutil, numpy as np
RP, KF, OP, KR, KP = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]); SNR = float(sys.argv[6]) if len(sys.argv) > 6 else 0.02
COMBF = float(sys.argv[7]) if len(sys.argv) > 7 else 0.0; COMBA = float(sys.argv[8]) if len(sys.argv) > 8 else 0.0   # D7b test: a comb line in every bin
os.makedirs(OP, exist_ok=True)
for f in ["t.npy", "used.npy", "psi.npy", "pok.npy", "psi_dry.npy", "pok_dry.npy"] + [f"base_{c}.npy" for c in ("carr", "eq", "core", "carrS", "eqS", "coreS")]:
    shutil.copy(f"{RP}/{f}", f"{OP}/{f}")
t = np.load(f"{OP}/t.npy"); used = np.load(f"{OP}/used.npy"); ui = np.flatnonzero(used); T = len(t)
W = np.load(KF)["W"]; wR = W[KR][ui].astype(np.float64); wP = W[KP][ui].astype(np.float64); del W
bc = np.load(f"{OP}/base_carr.npy"); psi = np.load(f"{OP}/psi.npy")
sqR = np.sign(np.sin(2 * math.pi * 128 * bc + 0.3)).astype(np.float32); sqP = np.sign(np.sin(2 * math.pi * psi / 4 + 0.7)).astype(np.float32)
aR = (SNR / np.linalg.norm(wR) * wR).astype(np.float32); aP = (SNR / np.linalg.norm(wP) * wP).astype(np.float32)   # despread SNR = SNR
cmb = (np.sin(2 * math.pi * COMBF * t + 0.5)).astype(np.float32); gB = np.random.default_rng(99).standard_normal(len(ui)).astype(np.float32) * COMBA
Y = np.lib.format.open_memmap(f"{OP}/Yu.npy", mode="w+", dtype=np.float16, shape=(T, len(ui))); rng = np.random.default_rng(17)
for a in range(0, T, 65536):
    n = min(65536, T - a); blk = rng.standard_normal((n, len(ui)), dtype=np.float32)
    blk += np.outer(sqR[a:a + n], aR) + np.outer(sqP[a:a + n], aP) + np.outer(cmb[a:a + n], gB); Y[a:a + n] = blk.astype(np.float16)
Y.flush()
days = np.unique(np.floor(t)); per = np.bincount(np.searchsorted(days, np.floor(t)))
json.dump(dict(T=int(T), days=int(len(days)), minutes_per_day_median=float(np.median(per)), keyR=KR, clockR="carr", kR=128, keyP=KP, clockP="pmode", kP=4,
               snr=SNR, comb_f=COMBF, comb_amp_per_bin=COMBA, pmode_valid=float(np.load(f"{OP}/pok.npy").mean())), open(f"{OP}/truth.json", "w"), indent=1)
print(f"synthetic segment-B prep {OP}: T {T} minutes on {len(days)} days (median {np.median(per):.0f} min/day), {len(ui)} bins; planted #{KR} carr k=128, #{KP} pmode k=4, SNR {SNR}")
