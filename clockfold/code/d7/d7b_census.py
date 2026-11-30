#!/usr/bin/env python3
"""D7b step C0 (D7b_PREREG, sealed ad196a83): clock-free census of the CONTROL series. Per segment, the random keys' despread
series (D7's sealed preparation; no clock, no real key) on the uniform 1-min grid of the segment's span (gaps zero-filled),
FFT with 4x zero padding (a quarter resolution element per bin), 0 < f <= 360 c/d. Per key, power relative to its local
median over +-60 resolution elements (implemented as medians of 480-bin blocks, linearly interpolated between block centres);
per frequency, the median over the random keys. A census line = a contiguous run of bins with that median > 10 (its peak).
Classification (D7b C7): (1) within 2/span of D7's existing notches (n c/d, n/0.99727 c/d) -> ALREADY NOTCHED; else (2) within
2/span of the nearest n + m/365.25, |m| <= 30 -> ASSIGNED (n, m); else (3) UNASSIGNED. M = max |m| over ASSIGNED, capped at 12.
Writes OUT/census_SEG.npz and prints the line table. Usage: d7b_census.py SEG PREP KEYS OUT [--nkeys N] [--batch B]"""
import os, sys, time, numpy as np
from scipy import fft as sfft
SEG, PREP, KEYS, OUT = sys.argv[1:5]; arg = lambda n, d: int(sys.argv[sys.argv.index(n) + 1]) if n in sys.argv else d
NK, BATCH, YEAR, SID, FMAX, THR = arg("--nkeys", 2000), arg("--batch", 16), 365.25, 0.99727, 360.0, 10.0
os.makedirs(OUT, exist_ok=True); t0 = time.time()
t = np.load(f"{PREP}/t.npy"); used = np.load(f"{PREP}/used.npy"); ui = np.flatnonzero(used)
Y = np.load(f"{PREP}/Yu.npy", mmap_mode="r"); Kz = np.load(KEYS); R = Kz["R"][:NK][:, ui].astype(np.float32); del Kz
span = t[-1] - t[0]; N = int(round(span * 1440)) + 1; idx = np.round((t - t[0]) * 1440).astype(np.int64)
assert np.all(np.diff(idx) > 0), "two samples on one grid minute"
nf = sfft.next_fast_len(4 * N); fr = np.fft.rfftfreq(nf, d=1 / 1440.0); keep = (fr > 0) & (fr <= FMAX); F = fr[keep]; NB = F.size
res = 1.0 / span; TOL = 2.0 / span; blk = 480
print(f"segment {SEG}: T {len(t)} minutes on a {N}-minute grid; nf {nf}; {NB} bins to 360 c/d; res {res:.3e} c/d; random keys {NK}", flush=True)
S = np.empty((len(t), NK), np.float32)                                              # despread the random keys (all at once)
for a in range(0, len(t), 65536): S[a:a + 65536] = np.asarray(Y[a:a + 65536], np.float32) @ R.T
S -= S.mean(0)
REL = np.empty((NK, NB), np.float16)
nbk = NB // blk; cen = (np.arange(nbk) + 0.5) * blk
for q in range(0, NK, BATCH):
    G = np.zeros((min(BATCH, NK - q), nf), np.float32); G[:, idx] = S[:, q:q + BATCH].T
    P = np.abs(sfft.rfft(G, axis=1, workers=16))[:, keep] ** 2; del G
    med = np.median(P[:, :nbk * blk].reshape(P.shape[0], nbk, blk), axis=2)
    L = np.stack([np.interp(np.arange(NB), cen, m) for m in med]); REL[q:q + P.shape[0]] = (P / np.maximum(L, 1e-30)).astype(np.float16)
    if q % (BATCH * 25) == 0: print(f"  keys {q}-{q + P.shape[0] - 1}: {time.time() - t0:.0f} s", flush=True)
del S
MED = np.empty(NB, np.float32)
for a in range(0, NB, 1 << 20): MED[a:a + (1 << 20)] = np.median(REL[:, a:a + (1 << 20)].astype(np.float32), axis=0)
del REL
hot = MED > THR; edges = np.flatnonzero(np.diff(np.concatenate([[0], hot.astype(np.int8), [0]])))
runs = list(zip(edges[0::2], edges[1::2])); lines = []
for a, b in runs:
    i = a + int(np.argmax(MED[a:b])); f = float(F[i]); n0 = round(f); ns = round(f * SID)
    if (n0 >= 1 and abs(f - n0) < TOL) or (ns >= 1 and abs(f - ns / SID) < TOL): cls, n, m = "already", n0, 0
    else:
        best = min(((abs(f - (round(f - mm / YEAR) + mm / YEAR)), round(f - mm / YEAR), mm) for mm in range(-30, 31)), key=lambda x: x[0])
        cls, n, m = ("assigned", best[1], best[2]) if best[0] < TOL else ("unassigned", 0, 0)
    lines.append((f, float(MED[i]), cls, int(n), int(m)))
asg = [l for l in lines if l[2] == "assigned"]; Mraw = max([abs(l[4]) for l in asg], default=0); M = min(Mraw, 12)
np.savez(f"{OUT}/census_{SEG}.npz", F=F, MED=MED, lines=np.array(lines, dtype=object), M=M, Mraw=Mraw, span=span, nkeys=NK)
print(f"census lines (median relative power > {THR:g}): {len(lines)}: already notched {sum(l[2] == 'already' for l in lines)}, "
      f"assigned {len(asg)}, unassigned {sum(l[2] == 'unassigned' for l in lines)}; max |m| {Mraw} -> M = {M}; {time.time() - t0:.0f} s")
for l in sorted(lines, key=lambda l: -l[1])[:40]: print(f"  f {l[0]:10.5f} c/d  median rel power {l[1]:8.1f}  {l[2]:10s}" + (f" n {l[3]} m {l[4]:+d}" if l[2] != "unassigned" else ""))
