#!/usr/bin/env python3
"""Diagnostic (synthetic only): despread one key on the CPU, apply the p-mode detrend, and compute the time-domain periodogram
around a frequency (c/d), plus the key's correlation with the planted keys. Usage: d7_pm_line.py PREP KEYS KEY F0_CPD"""
import sys, json, numpy as np
PREP, KEYS, KEY, F0 = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4])
t = np.load(f"{PREP}/t.npy"); pok = np.load(f"{PREP}/pok.npy"); used = np.load(f"{PREP}/used.npy"); tr = json.load(open(f"{PREP}/truth.json"))
Kz = np.load(KEYS); W = Kz["W"]; w = W[KEY][used].astype(np.float32); Y = np.load(f"{PREP}/Yu.npy", mmap_mode="r"); s = np.empty(len(t), np.float32)
for a in range(0, len(t), 65536): s[a:a + 65536] = np.asarray(Y[a:a + 65536], np.float32) @ w
V = np.flatnonzero(pok); tv = t[V]; sv = s[V].astype(np.float64)
lo = np.searchsorted(tv, tv - 1 / 48); hi = np.searchsorted(tv, tv + 1 / 48, side="right"); c = np.concatenate([[0], np.cumsum(sv)]); sv -= (c[hi] - c[lo]) / (hi - lo)
for nm in ("idxA", "idxB", "idxC"):
    wk = W[tr[nm]][used]; print(f"corr with planted {nm} #{tr[nm]}: {float(w @ wk / np.linalg.norm(w) / np.linalg.norm(wk)):+.3f}")
res = 1 / (tv[-1] - tv[0]); fr = F0 + np.arange(-80, 81) * res / 4; P = np.zeros(len(fr))
for i0 in range(0, len(fr), 20):
    E = np.exp(-2j * np.pi * np.outer(fr[i0:i0 + 20], tv)); P[i0:i0 + 20] = np.abs(E @ sv) ** 2
far = np.r_[0:60, 101:161]; r = P / P[far].mean(); i = int(np.argmax(r))
print(f"time-domain periodogram {fr[0]:.4f}..{fr[-1]:.4f} c/d (quarter-resolution steps): peak {fr[i]:.5f} c/d, ratio to wings {r[i]:.1f}; "
      f"at F0 {r[80]:.1f}; top 5 ratios {np.sort(r)[-5:][::-1].round(1)}")
