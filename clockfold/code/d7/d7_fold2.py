#!/usr/bin/env python3
"""D7 fold engine v2 (replaces d7_fold.py before any real data; same statistic, vectorised, + MASKED_CANDIDATE rules).
Inputs/usage as d7_fold.py: PREP (t.npy, Y.npy float16 memmap (T, nb), used.npy, base_<clock>.npy) and KEYS (W real, R random).
Per key: despread s = W.y; for each of six rotation clocks x 41 rates (true + 40 wrong, default_rng(11)), phase-binned FFT (M bins
per cycle, Nyquist above the 4-min bit), harmonics with periods 4 min .. 3.5 d, decoys 5 <= |j| <= 60, p = (1 + r/n)^-n.
Masking, all on the GPU through index maps fixed by the geometry (at most one harmonic of a wrong rate lies within TOL = 2/span of
any frequency): a true test is masked when some wrong rate has p < 1e-4 within TOL (clock-independent line); C2-type notches at
n c/d and n/0.99727 c/d. Streams per key and clock: minimum counted p (+ k); counted tests; global counts below 1e-2 / 1e-3;
leave-one-out minima per wrong rate (lines from the other 39). MASKED_CANDIDATE_PREREG: every masked true test with p < 1e-6 is
saved with its strongest masking-line p (rule 2: >= 1e3 stronger) and its odd-multiple family minimum p (Amendment 1: 3k, 5k, 7k
inside the tested range and outside the notches, masked or not, p < 1e-4); the sidelobe clause and the peak-frequency rule
(Amendment 3) are applied downstream to the saved list (d7_masked.py). Also saved: the masked fraction (true tests within TOL of a
wrong-rate harmonic). --dry SEED: random clock phase per UT day. Usage: d7_fold2.py PREP KEYS OUTDIR [--cpu] [--dry S] [--kd N] [--kf N] [--keys a:b]"""
import os, sys, math, time, json, numpy as np
CPU = "--cpu" in sys.argv
if CPU:
    import numpy as xp; import scipy.sparse as xsp
else:
    import cupy as xp; import cupyx.scipy.sparse as xsp
def arg(n, d, f=int): return f(sys.argv[sys.argv.index(n) + 1]) if n in sys.argv else d
PREP, KEYS, OUT = sys.argv[1:4]; KD = arg("--kd", 512); KF = arg("--kf", 64); DRY = arg("--dry", -1); KR = arg("--keys", "", str)
KR16 = arg("--kread", 2048)   # keys despread per pass over the spectra (held as float16)
BINMEAN = "--binmean" in sys.argv   # TEST: fold on the mean per phase bin (occupancy-normalised) instead of the sum
MINBIT = arg("--max-bit-min", 4.0, float); BLOCK = arg("--block", 131072); MASKSAVE = 1e-6
os.makedirs(OUT, exist_ok=True)
CLK = ["carr", "eq", "core", "carrS", "eqS", "coreS"]
W_CARR, W_EQ, W_CORE = 14.1844, 14.713, 430e-9 * 86400 * 360
RATE = {"carr": 1 / 27.2753, "eq": (W_EQ - 0.9856) / 360, "core": (W_CORE - 0.9856) / 360, "carrS": W_CARR / 360, "eqS": W_EQ / 360, "coreS": W_CORE / 360}
r0 = np.random.default_rng(11); SC = np.concatenate([[1.0], 1 + r0.choice([-1, 1], 40) * r0.uniform(0.015, 0.025, 40)]); NW = len(SC) - 1
J = np.concatenate([np.arange(-60, -4), np.arange(5, 61)]); LINE_P = 1e-4; SIDDAY = 0.99727
t = np.load(f"{PREP}/t.npy"); T = len(t); SPAN = float(t[-1] - t[0]); TOL = 2.0 / SPAN
used = np.load(f"{PREP}/used.npy"); ui = np.flatnonzero(used)
YU = os.path.exists(f"{PREP}/Yu.npy")                                     # preferred: (T, n_used) float16, used bins only, contiguous
Y = np.load(f"{PREP}/Yu.npy" if YU else f"{PREP}/Y.npy", mmap_mode="r")
YPATH = f"{PREP}/Yu.npy" if YU else f"{PREP}/Y.npy"; YOFF = Y.offset; YNC = Y.shape[1]; YDT = Y.dtype
def yblock(r0_, n_):
    """rows [r0_, r0_ + n_) by a plain read (page cache, not process RSS)"""
    with open(YPATH, "rb") as fh:
        fh.seek(YOFF + r0_ * YNC * YDT.itemsize); return np.frombuffer(fh.read(n_ * YNC * YDT.itemsize), dtype=YDT).reshape(-1, YNC)
BASE = {c: np.load(f"{PREP}/base_{c}.npy") for c in CLK}
if DRY >= 0:
    day = np.floor(t).astype(np.int64); _, inv = np.unique(day, return_inverse=True); U = np.random.default_rng(DRY).uniform(0, 1, inv.max() + 1)[inv]
    BASE = {c: b + U for c, b in BASE.items()}
K = np.load(KEYS); NREAL = len(K["W"]); Wall = np.vstack([K["W"], K["R"]]).astype(np.float32, copy=False); del K
PMODE = "--pmode" in sys.argv; PMSUB = arg("--pmsub", 128)               # --pmode: also fold the same despread series on the GOLF p-mode clock
if PMODE:
    import d7_pmode as PM; PM.NREAL = NREAL
if not CPU: xp.fft.config.get_plan_cache().set_size(0)                   # no cuFFT plan cache (workspace per size piles up)
a, b = (int(x) for x in KR.split(":")) if KR else (0, len(Wall))
def ks_for(r): k = np.arange(1, int(1 / (r * MINBIT / 1440)) + 1); P = 1 / (k * r); return k[(P >= MINBIT / 1440) & (P <= 3.5)]
C7F = arg("--c7", "", str); C7SEG = arg("--c7seg", "", str)        # D7b C7: frozen comb list (d7b_c7_lines.txt), this segment's lines
C7 = np.sort(np.array([float(l.split()[3]) for l in open(C7F) if l.startswith(C7SEG + " ")])) if C7F else np.zeros(0)
if C7F: assert C7SEG and len(C7), "--c7 needs --c7seg with lines in the file"
def notch(f):
    f = np.asarray(f, float); n1 = np.round(f); n2 = np.round(f * SIDDAY)
    out = ((n1 >= 1) & (np.abs(f - n1) < TOL)) | ((n2 >= 1) & (np.abs(f - n2 / SIDDAY) < TOL))
    if len(C7):                                                                  # D7b C7: within 2/span of a frozen comb line
        i = np.clip(np.searchsorted(C7, f), 1, len(C7) - 1); out |= np.minimum(np.abs(f - C7[i - 1]), np.abs(f - C7[i])) < TOL
    return out
def nearmap(fa, fb):
    """index into fb of the harmonic within TOL of each fa (-1 if none)"""
    i = np.clip(np.searchsorted(fb, fa), 1, len(fb) - 1); j = np.where(np.abs(fb[i - 1] - fa) <= np.abs(fb[i] - fa), i - 1, i)
    return np.where(np.abs(fb[j] - fa) < TOL, j, -1)
GEOM = {}
for c in CLK:
    for si, s in enumerate(SC):
        lo, hi = float((BASE[c] * s).min()), float((BASE[c] * s).max()); Phi = int(math.floor(hi - lo)); ks = ks_for(RATE[c] * s)
        need = int(ks.max()) * Phi + 61; M = 1 << int(math.ceil(math.log2(2 * need / Phi + 2))); nb = Phi * M
        f = ks * RATE[c] * s; m = ks * Phi; di = m[:, None] + J[None, :]; ok = (di % Phi != 0) & (di > 0) & (di < nb // 2 + 1)
        GEOM[(c, si)] = dict(c=c, s=s, Phi=Phi, M=M, nb=nb, ks=ks, f=f, cnt=~notch(f), m=m, n=ok.sum(1).astype(np.float32))   # small; big arrays on demand
def heavy(g):
    """phase-bin indices for one geometry, built on demand (int32; ~17 MB per fold at 2.1 M samples)"""
    ph = BASE[g["c"]] * g["s"]; ph = ph - ph.min(); keep = np.flatnonzero(ph < g["Phi"]); return keep.astype(np.int64), np.floor(ph[keep] * g["M"]).astype(np.int32)
MAPS = {}
for c in CLK:
    fs = [GEOM[(c, si)]["f"] for si in range(len(SC))]
    MAPS[(c, "true")] = [nearmap(fs[0], fs[j]).astype(np.int32) for j in range(1, len(SC))]                         # true test -> wrong j
    MAPS[(c, "loo")] = [[nearmap(fs[j], fs[jj]).astype(np.int32) if jj != j else None for jj in range(1, len(SC))] for j in range(1, len(SC))]
    ks0 = GEOM[(c, 0)]["ks"]; pos = {int(k): i for i, k in enumerate(ks0)}
    MAPS[(c, "fam")] = [np.array([pos.get(int(m * k), -1) if (pos.get(int(m * k), -1) >= 0 and GEOM[(c, 0)]["cnt"][pos[int(m * k)]]) else -1 for k in ks0]) for m in (3, 5, 7)]
MASKFRAC = {c: float(np.mean(np.any(np.stack(MAPS[(c, "true")]) >= 0, 0))) for c in CLK}
CFRAC = ", ".join("%s %.4f" % (c, np.mean(GEOM[(c, 0)]["cnt"])) for c in CLK)
print(f"v2 backend {'NumPy' if CPU else 'CuPy'}; T {T}, span {SPAN:.1f} d, used bins {len(ui)}; keys {a}:{b} of {len(Wall)} ({NREAL} real); dry={DRY}; binmean={BINMEAN}; "
      f"c7 {C7SEG + ':' + str(len(C7)) if len(C7) else 'off'}; counted fraction {CFRAC}; M carr {GEOM[('carr', 0)]['M']}, Phi {GEOM[('carr', 0)]['Phi']}; masked fraction {', '.join(f'{c} {v:.3f}' for c, v in MASKFRAC.items())}", flush=True)
def despread(Wc, dtype=None):
    S = xp.zeros((len(Wc), T), dtype or xp.float32); Wg = xp.asarray(Wc[:, ui])
    for r0_ in range(0, T, BLOCK):
        blk = yblock(r0_, min(BLOCK, T - r0_)); blk = blk if YU else np.ascontiguousarray(blk[:, ui])
        Yb = xp.asarray(blk).astype(xp.float32); S[:, r0_:r0_ + len(Yb)] = (Wg @ Yb.T).astype(S.dtype); del Yb   # float16 upload, convert on device
    return S
def fold_p(S, g):
    kp, ix = heavy(g); keep = xp.asarray(kp); nk = len(kp)
    wts = (1.0 / np.bincount(ix, minlength=g["nb"])[ix]).astype(np.float32) if BINMEAN else np.ones(nk, np.float32)
    B = xsp.csr_matrix((xp.asarray(wts), (xp.asarray(ix), xp.arange(nk, dtype=xp.int32))), shape=(g["nb"], nk)); del kp, ix, wts
    dih = g["m"][:, None] + J[None, :]; okh = (dih % g["Phi"] != 0) & (dih > 0) & (dih < g["nb"] // 2 + 1)
    di = xp.asarray(np.clip(dih, 0, g["nb"] // 2).astype(np.int32)); okx = xp.asarray(okh.astype(np.float32)); del dih, okh
    n = xp.asarray(g["n"]); m = xp.asarray(g["m"]); out = []
    for q in range(0, S.shape[0], KF):
        Sb = (B @ S[q:q + KF][:, keep].astype(xp.float32).T).T; P = xp.abs(xp.fft.rfft(xp.ascontiguousarray(Sb), axis=1)) ** 2; del Sb
        null = (P[:, di] * okx[None]).sum(2) / xp.maximum(n, 1)[None]; r = P[:, m] / null; out.append((1 + r / n[None]) ** (-n[None])); del P
    return xp.concatenate(out, 0)
def take(A, idx):
    """A[:, idx] with idx -1 -> +inf p (no line)"""
    ii = xp.asarray(np.maximum(idx, 0)); v = A[:, ii]; return xp.where(xp.asarray(idx >= 0)[None], v, xp.inf)
def stream_chunk(k0, k1, S=None, td=0.0):
    t1 = time.time()
    if S is None: S = despread(Wall[k0:k1]); td = time.time() - t1
    nk = k1 - k0; tf = 0.0
    minp = np.ones((nk, len(CLK))); argk = np.zeros((nk, len(CLK)), np.int32); ncnt = np.zeros(nk, np.int64)
    below = np.zeros(2, np.int64); total = 0; loo = np.ones(NW); masked = []; isreal = xp.asarray((np.arange(k0, k1) < NREAL))
    for ci, c in enumerate(CLK):
        t2 = time.time(); g0 = GEOM[(c, 0)]; Pt = fold_p(S, g0); Pw = [fold_p(S, GEOM[(c, si)]) for si in range(1, len(SC))]; tf += time.time() - t2
        Lmin = xp.full(Pt.shape, xp.inf)                                         # strongest wrong-rate p within TOL of each true test
        for j in range(NW): Lmin = xp.minimum(Lmin, take(Pw[j], MAPS[(c, "true")][j]))
        mask = Lmin < LINE_P; cnt = xp.asarray(g0["cnt"])[None] & ~mask; Pc = xp.where(cnt, Pt, xp.inf)
        mi = xp.argmin(Pc, 1); mv = Pc[xp.arange(nk), mi]
        mvh = mv.get() if not CPU else mv; mih = mi.get() if not CPU else mi
        ok = np.isfinite(mvh); minp[ok, ci] = mvh[ok]; argk[ok, ci] = g0["ks"][mih[ok]]
        ncnt += (cnt.sum(1).get() if not CPU else cnt.sum(1)); below += [int((Pc < 1e-2).sum()), int((Pc < 1e-3).sum())]; total += int(cnt.sum())
        fam = xp.full(Pt.shape, xp.inf)
        for mp_ in MAPS[(c, "fam")]: fam = xp.minimum(fam, take(Pt, mp_))
        sel = mask & xp.asarray(g0["cnt"])[None] & (Pt < MASKSAVE)               # masked (by a line, not a notch) and strong
        if bool(sel.any()):
            kk, ii = xp.nonzero(sel); kk = kk.get() if not CPU else kk; ii = ii.get() if not CPU else ii
            pt = (Pt[sel].get() if not CPU else Pt[sel]); pl = (Lmin[sel].get() if not CPU else Lmin[sel]); pf = (fam[sel].get() if not CPU else fam[sel])
            masked += [(int(k0 + k_), c, int(g0["ks"][i_]), float(g0["f"][i_]), float(p1), float(p2), float(p3)) for k_, i_, p1, p2, p3 in zip(kk, ii, pt, pl, pf)]
        for j in range(NW):                                                      # leave-one-out on real keys
            gj = GEOM[(c, j + 1)]; Lo = xp.zeros(Pw[j].shape, bool)
            for jj in range(NW):
                if jj != j: Lo |= take(Pw[jj], MAPS[(c, "loo")][j][jj]) < LINE_P
            cw = xp.asarray(gj["cnt"])[None] & ~Lo & isreal[:, None]
            if bool(cw.any()): loo[j] = min(loo[j], float(xp.where(cw, Pw[j], xp.inf).min()))
        del Pt, Pw, Lmin, mask, Pc, fam
        if not CPU: xp.get_default_memory_pool().free_all_blocks()                # no fragmentation build-up across clocks
    del S
    np.savez(f"{OUT}/chunk_{k0:07d}_{k1:07d}.tmp.npz", k0=k0, k1=k1, minp=minp, argk=argk, ncnt=ncnt, below=below, total=total, loo=loo,
             nreal=NREAL, masked=np.array(masked, dtype=object), maskfrac=np.array([MASKFRAC[c] for c in CLK]))
    os.replace(f"{OUT}/chunk_{k0:07d}_{k1:07d}.tmp.npz", f"{OUT}/chunk_{k0:07d}_{k1:07d}.npz")   # atomic: a crash never leaves a "done" file
    gm = (xp.get_default_memory_pool().total_bytes() / 1e9) if not CPU else 0.0
    print(f"  keys {k0}-{k1 - 1}: {time.time() - t1:.0f} s (despread {td:.0f}, folds {tf:.0f}; GPU pool {gm:.1f} GB); counted {total}; below 1e-2 {below[0]}, "
          f"1e-3 {below[1]}; masked strong {len(masked)}", flush=True)
t0 = time.time()
for r0 in range(a, b, KR16):                                                   # one pass over the spectra per KR16 keys
    r1 = min(b, r0 + KR16); subs = [(k0, min(r1, k0 + KD)) for k0 in range(r0, r1, KD)]
    pmsubs = lambda k0, k1: [(q, min(k1, q + PMSUB)) for q in range(k0, k1, PMSUB)]
    done_ = lambda p: os.path.exists(p) and os.path.getsize(p) > 0
    need_rot = lambda k0, k1: not done_(f"{OUT}/chunk_{k0:07d}_{k1:07d}.npz")
    need_pm = lambda q0, q1: PMODE and not done_(f"{OUT}/pm_chunk_{q0:07d}_{q1:07d}.npz")
    todo = [(k0, k1) for k0, k1 in subs if need_rot(k0, k1) or any(need_pm(*q) for q in pmsubs(k0, k1))]
    if not todo: continue
    t2 = time.time(); S16 = despread(Wall[r0:r1], xp.float16)                   # written block by block (|s| << 65504; p is scale-invariant)
    if not CPU: xp.get_default_memory_pool().free_all_blocks()
    td = (time.time() - t2) / len(subs)
    for k0, k1 in todo:
        if need_rot(k0, k1): stream_chunk(k0, k1, S16[k0 - r0:k1 - r0], td)    # stays float16; each fold batch converts its own 32 keys
        for q0, q1 in pmsubs(k0, k1):
            if need_pm(q0, q1):
                PM.chunk(q0, q1, S16[q0 - r0:q1 - r0])
                if not CPU: xp.get_default_memory_pool().free_all_blocks()
    del S16
    if not CPU: xp.get_default_memory_pool().free_all_blocks()
json.dump(dict(prep=PREP, keys=KEYS, dry=DRY, minbit=MINBIT, pmode=PMODE, done=time.strftime("%F %T"), seconds=time.time() - t0), open(f"{OUT}/done_{a}_{b}.json", "w"))
print(f"DONE {time.time() - t0:.0f} s", flush=True)
