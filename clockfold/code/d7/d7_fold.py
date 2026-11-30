#!/usr/bin/env python3
"""D7 fold engine (D7_PREREG STATISTIC/DECISION; design from ~/eovsa/kf/kf_fold_gpu.py, Test 11). GPU (CuPy) or CPU (--cpu).
PREP directory (one segment): t.npy (T,) days since 2010-01-01 UT; Y.npy (T, nb) float16 memmap = cleaned per-bin series (0 where
missing); used.npy (nb,) bool; base_<clock>.npy (T,) clock phase in cycles for the six rotation clocks.
KEYS npz: W (NK, nb) real keys, R (NR, nb) random keys (zero-sum over used bins, as built by d7_keys).
For each key: despread s(t) = W . y(t); fold on each rotation clock x 41 rates (true + 40 wrong, rate x (1 +- U(1.5%, 2.5%)),
default_rng(11) as every search); phase-binned FFT with M bins per cycle (M = smallest power of 2 with Nyquist above the 4-min
bit plus decoys); harmonics k with periods 4 min .. 3.5 d; local decoys 5 <= |j| <= 60 (not clock harmonics); p = (1 + r/n)^-n.
Counted tests exclude: solar-day, sidereal-day and SDO-orbital harmonics (n/1.0, n/0.99727 c/d; +-2/T), and for each key its own
clock-independent lines (any wrong rate p < 1e-4 at that frequency, +-2/T). Streams per key: minimum counted p per clock (+ k),
counted test count; per chunk: counts below 1e-2 / 1e-3; leave-one-out per wrong rate j: minimum counted p over the j-th wrong-rate
folds with lines from the other 39 (the empirical calibration). --dry SEED: every clock gets a random phase per UT day.
Usage: d7_fold.py PREP KEYS OUTDIR [--cpu] [--dry SEED] [--kd 1024] [--kf 64] [--keys a:b] [--max-bit-min 4]"""
import os, sys, math, time, json, numpy as np
CPU = "--cpu" in sys.argv
if CPU: import numpy as xp
else: import cupy as xp
def arg(n, d, f=int): return f(sys.argv[sys.argv.index(n) + 1]) if n in sys.argv else d
PREP, KEYS, OUT = sys.argv[1:4]; KD = arg("--kd", 1024); KF = arg("--kf", 64); DRY = arg("--dry", -1)
KR = arg("--keys", "", str); MINBIT = arg("--max-bit-min", 4.0, float); BLOCK = arg("--block", 131072)
os.makedirs(OUT, exist_ok=True)
CLK = ["carr", "eq", "core", "carrS", "eqS", "coreS"]
W_CARR, W_EQ, W_CORE = 14.1844, 14.713, 430e-9 * 86400 * 360
RATE = {"carr": 1 / 27.2753, "eq": (W_EQ - 0.9856) / 360, "core": (W_CORE - 0.9856) / 360, "carrS": W_CARR / 360, "eqS": W_EQ / 360, "coreS": W_CORE / 360}
r0 = np.random.default_rng(11); SC = np.concatenate([[1.0], 1 + r0.choice([-1, 1], 40) * r0.uniform(0.015, 0.025, 40)])
J = np.concatenate([np.arange(-60, -4), np.arange(5, 61)]); LINE_P = 1e-4; SIDDAY = 0.99727
t = np.load(f"{PREP}/t.npy"); T = len(t); SPAN = float(t[-1] - t[0]); TOL = 2.0 / SPAN
Y = np.load(f"{PREP}/Y.npy", mmap_mode="r"); used = np.load(f"{PREP}/used.npy"); ui = np.flatnonzero(used)
BASE = {c: np.load(f"{PREP}/base_{c}.npy") for c in CLK}
if DRY >= 0:
    day = np.floor(t).astype(np.int64); _, inv = np.unique(day, return_inverse=True); U = np.random.default_rng(DRY).uniform(0, 1, inv.max() + 1)[inv]
    BASE = {c: b + U for c, b in BASE.items()}
K = np.load(KEYS); Wall = np.vstack([K["W"], K["R"]]).astype(np.float32); NREAL = len(K["W"])
a, b = (int(x) for x in KR.split(":")) if KR else (0, len(Wall))
def ks_for(c, s):
    r = RATE[c] * s; k = np.arange(1, int(1 / (r * MINBIT / 1440)) + 1); P = 1 / (k * r); return k[(P >= MINBIT / 1440) & (P <= 3.5)]
def notch(f): f = np.asarray(f, float); n1 = np.round(f); n2 = np.round(f * SIDDAY); return ((n1 >= 1) & (np.abs(f - n1) < TOL)) | ((n2 >= 1) & (np.abs(f - n2 / SIDDAY) < TOL))
GEOM = {}
for c in CLK:
    for si, s in enumerate(SC):
        ph = BASE[c] * s; ph = ph - ph.min(); Phi = int(math.floor(ph.max())); keep = ph < Phi; ks = ks_for(c, s)
        need = int(ks.max()) * Phi + 61; M = 1 << int(math.ceil(math.log2(2 * need / Phi + 2)))
        idx = np.floor(ph[keep] * M).astype(np.int64); f = ks * RATE[c] * s
        GEOM[(c, si)] = dict(Phi=Phi, M=M, keep=np.flatnonzero(keep), idx=idx, ks=ks, f=f, cnt=~notch(f))
print(f"backend {'NumPy' if CPU else 'CuPy'}; T {T} min-samples, span {SPAN:.1f} d, used bins {len(ui)}; keys {a}:{b} of {len(Wall)} "
      f"({NREAL} real); dry={DRY}; bits >= {MINBIT} min; M carr {GEOM[('carr', 0)]['M']}, Phi {GEOM[('carr', 0)]['Phi']}", flush=True)
def despread(Wc):
    S = xp.zeros((len(Wc), T), xp.float32); Wg = xp.asarray(Wc[:, ui])
    for r0_ in range(0, T, BLOCK):
        Yb = xp.asarray(np.asarray(Y[r0_:r0_ + BLOCK][:, ui], dtype=np.float32)); S[:, r0_:r0_ + len(Yb)] = Wg @ Yb.T
    return S
def fold_p(S, g):
    """p (keys, nks) at the clock harmonics for geometry g"""
    nb = g["Phi"] * g["M"]; keep = xp.asarray(g["keep"]); idx = xp.asarray(g["idx"]); out = []
    m = g["ks"] * g["Phi"]; di = m[:, None] + J[None, :]; ok = (di % g["Phi"] != 0) & (di > 0) & (di < nb // 2)
    dic = xp.asarray(np.clip(di, 0, nb // 2 - 1)); okx = xp.asarray(ok.astype(np.float32)); n = xp.asarray(ok.sum(1).astype(np.float32))
    for q in range(0, len(S), KF):
        Ss = S[q:q + KF][:, keep]; Sb = xp.zeros((len(Ss), nb), xp.float32)
        for i in range(len(Ss)): Sb[i] = xp.bincount(idx, weights=Ss[i], minlength=nb)
        P = xp.abs(xp.fft.rfft(Sb, axis=1)) ** 2; del Sb
        null = (P[:, dic] * okx[None]).sum(2) / xp.maximum(n, 1)[None]; r = P[:, xp.asarray(m)] / null
        out.append((1 + r / n[None]) ** (-n[None])); del P
    return xp.concatenate(out, 0)
def stream_chunk(k0, k1):
    t1 = time.time(); S = despread(Wall[k0:k1]); nk = k1 - k0
    minp = np.ones((nk, len(CLK))); argk = np.zeros((nk, len(CLK)), np.int32); ncnt = np.zeros(nk, np.int64)
    below = np.zeros(2, np.int64); total = 0; loo = np.ones(len(SC) - 1)
    for ci, c in enumerate(CLK):
        Pt = fold_p(S, GEOM[(c, 0)]); Pt = Pt.get() if not CPU else Pt; ft = GEOM[(c, 0)]["f"]; base_ok = GEOM[(c, 0)]["cnt"]
        WL = []                                                           # per wrong rate: (p array, frequencies)
        for si in range(1, len(SC)):
            g = GEOM[(c, si)]; Pw = fold_p(S, g); WL.append((Pw.get() if not CPU else Pw, g["f"], g["cnt"]))
        for kk in range(nk):                                              # per-key line masks
            lines = [np.where(pw[kk] < LINE_P, fw, np.nan) for pw, fw, _ in WL]
            allL = np.sort(np.concatenate([l[np.isfinite(l)] for l in lines])) if lines else np.array([])
            def near(fq, L): 
                if len(L) == 0: return np.zeros(len(fq), bool)
                i = np.clip(np.searchsorted(L, fq), 1, len(L) - 1); return np.minimum(np.abs(fq - L[i - 1]), np.abs(fq - L[i])) < TOL
            cnt = base_ok & ~near(ft, allL); pv = Pt[kk][cnt]
            if len(pv): j = int(np.argmin(pv)); minp[kk, ci] = pv[j]; argk[kk, ci] = GEOM[(c, 0)]["ks"][cnt][j]
            ncnt[kk] += cnt.sum(); below += [(pv < 1e-2).sum(), (pv < 1e-3).sum()]; total += len(pv)
            if k0 + kk < NREAL:                                           # leave-one-out on real keys only
                for j_, (pw, fw, okw) in enumerate(WL):
                    Lo = np.sort(np.concatenate([l[np.isfinite(l)] for jj, l in enumerate(lines) if jj != j_])) if len(lines) > 1 else np.array([])
                    cw = okw & ~near(fw, Lo)
                    if cw.any(): loo[j_] = min(loo[j_], float(pw[kk][cw].min()))
        del Pt, WL
    del S
    np.savez(f"{OUT}/chunk_{k0:07d}_{k1:07d}.npz", k0=k0, k1=k1, minp=minp, argk=argk, ncnt=ncnt, below=below, total=total, loo=loo, nreal=NREAL)
    print(f"  keys {k0}-{k1 - 1}: {time.time() - t1:.0f} s; counted {total}; below 1e-2 {below[0]}, 1e-3 {below[1]}", flush=True)
t0 = time.time()
for k0 in range(a, b, KD):
    k1 = min(b, k0 + KD)
    if not os.path.exists(f"{OUT}/chunk_{k0:07d}_{k1:07d}.npz"): stream_chunk(k0, k1)
json.dump(dict(prep=PREP, keys=KEYS, dry=DRY, minbit=MINBIT, done=time.strftime("%F %T"), seconds=time.time() - t0), open(f"{OUT}/done_{a}_{b}.json", "w"))
print(f"DONE {time.time() - t0:.0f} s", flush=True)
