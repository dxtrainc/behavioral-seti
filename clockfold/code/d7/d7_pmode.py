#!/usr/bin/env python3
"""D7 p-mode clock fold (D7_PREREG STATISTIC: "the GOLF p-mode clock (to 2022-02-28), bits k = 2..22; the Test 20 statistic").
Clock: psi = GOLF MEAN 2.4-3.9 mHz analytic phase in cycles at each sample (d7_psi.py, Test 20 golf_full unchanged); samples with
pok only. Series: despread s = W.y (as d7_fold2), then the registered p-mode detrend, s minus its 1-h running mean (linear, so
applying it to the despread series equals applying it per bin; the per-bin flare clip belongs to the pre-processing amendment).
Fold (Test 20 fold() copied): ph = psi*(1+d) - min, Phi whole cycles, M = 8 bins per cycle, |rfft|^2 zero-padded to
next_fast_len(4 Phi M); bit k tested at m = round(nf/(M k)) (1/k cycles per clock cycle) against decoys m + round(u*step),
5 <= |u| <= 60, |j| <= 0.15 m; p = (1 + r/n)^-n. k = 1 (the oscillation itself) reported, not counted.
Wrong clocks: d from default_rng(11) as Test 20 / d7_fold2 (40). Test frequency f = (1+d)/(k P_MEAN). Masking as d7_fold2: a true
test is masked when a wrong-clock test (k >= 2, same key) with p < 1e-4 lies within TOL = 2/span; solar/sidereal-day harmonics
notched within TOL (d7_fold2 notch()). MASKED_CANDIDATE: masked tests with p < 1e-6 saved with line p and odd-multiple family p
(the fold's own power at 3m, 5m, 7m with the same decoy rule, outside the notches).
--dry S: random clock phase per UT day. --inj "key,k,amp,seed[;...]" (SYNTHETIC ONLY): adds amp * sq(psi/k + phase) * (W_j . W_key)
to every key's series, i.e. exactly the despread image of amp * sq * W_key(bin) planted in y (amp = per-sample SNR / |W_key|).
Usage: d7_pmode.py PREP KEYS OUTDIR [--keys a:b] [--kd N] [--kf N] [--dry S] [--inj ...] [--cpu]"""
import os, sys, math, time, json, numpy as np
CPU = "--cpu" in sys.argv
if CPU:
    import numpy as xp; import scipy.sparse as xsp
else:
    import cupy as xp; import cupyx.scipy.sparse as xsp
from scipy.fft import next_fast_len
def arg(n, d, f=int): return f(sys.argv[sys.argv.index(n) + 1]) if n in sys.argv else d
PREP, KEYS, OUT = sys.argv[1:4]; KD = arg("--kd", 256); KF = arg("--kf", 16) if __name__ == "__main__" else arg("--pmkf", 8); DRY = arg("--dry", -1); KR = arg("--keys", "", str)
INJ = arg("--inj", "", str); NOISE = arg("--noise", -1);   # --noise S (TEST ONLY): independent N(0,1) series per key instead of the despread
KR16 = arg("--kread", 2048); BLOCK = arg("--block", 131072)
M, PAD, LINE_P, MASKSAVE, SIDDAY, RUNW = 8, 4, 1e-4, 1e-6, 0.99727, 1.0 / 24
KS = np.arange(1, 23); NK = len(KS)                                                        # k = 1 diagnostic + 2..22 counted
os.makedirs(OUT, exist_ok=True)
r0 = np.random.default_rng(11); SC = np.concatenate([[1.0], 1 + r0.choice([-1, 1], 40) * r0.uniform(0.015, 0.025, 40)]); NW = len(SC) - 1
U = np.concatenate([np.arange(-60, -4), np.arange(5, 61)])
t_all = np.load(f"{PREP}/t.npy"); T = len(t_all); psi_all = np.load(f"{PREP}/psi.npy"); pok = np.load(f"{PREP}/pok.npy")
DRYSHIFT = DRY >= 0 and os.path.exists(f"{PREP}/psi_dry.npy")                  # D7 Amendment 3 (3): dry = GOLF shifted -1000.3 d (d7_prep)
if DRYSHIFT: psi_fold = np.load(f"{PREP}/psi_dry.npy"); pok = np.load(f"{PREP}/pok_dry.npy")
else: psi_fold = psi_all
V = np.flatnonzero(pok); t = t_all[V]; psi = psi_fold[V].copy(); NV = len(V)
P_MEAN = (t[-1] - t[0]) * 86400 / (psi[-1] - psi[0]); SPAN = (t[-1] - t[0]) * 86400; TOL = 2.0 / SPAN       # Hz
if DRY >= 0 and not DRYSHIFT:                                                   # legacy synthetic preps only (no psi_dry)
    day = np.floor(t).astype(np.int64); _, inv = np.unique(day, return_inverse=True); psi = psi + np.random.default_rng(DRY).uniform(0, 1, inv.max() + 1)[inv]
RLO = np.searchsorted(t, t - RUNW / 2); RHI = np.searchsorted(t, t + RUNW / 2, side="right")                    # 1-h running mean
used = np.load(f"{PREP}/used.npy"); ui = np.flatnonzero(used)
YU = os.path.exists(f"{PREP}/Yu.npy"); YPATH = f"{PREP}/Yu.npy" if YU else f"{PREP}/Y.npy"
Y = np.load(YPATH, mmap_mode="r"); YOFF = Y.offset; YNC = Y.shape[1]; YDT = Y.dtype; del Y
def yblock(a_, n_):
    with open(YPATH, "rb") as fh:
        fh.seek(YOFF + a_ * YNC * YDT.itemsize); return np.frombuffer(fh.read(n_ * YNC * YDT.itemsize), dtype=YDT).reshape(-1, YNC)
if __name__ == "__main__":
    K = np.load(KEYS); NREAL = len(K["W"]); Wall = np.vstack([K["W"], K["R"]]).astype(np.float32, copy=False); del K
    a, b = (int(x) for x in KR.split(":")) if KR else (0, len(Wall))
else:
    Wall = NREAL = None; a = b = 0                                   # imported by d7_fold2 --pmode: it sets NREAL and passes the series
def notch(f):
    f = np.asarray(f, float) * 86400.0; tol = TOL * 86400.0; n1 = np.round(f); n2 = np.round(f * SIDDAY)
    return ((n1 >= 1) & (np.abs(f - n1) < tol)) | ((n2 >= 1) & (np.abs(f - n2 / SIDDAY) < tol))
GEOM = []
for si, s in enumerate(SC):
    ph = psi * s; ph = ph - ph.min(); Phi = int(math.floor(ph.max())); nf = next_fast_len(PAD * Phi * M); step = nf / (Phi * M)
    m = np.round(nf / (M * KS)).astype(np.int64); js = np.round(U * step).astype(np.int64)
    pos = {}
    for h in (1, 3, 5, 7): pos[h] = h * m
    f = s / (KS * P_MEAN)
    GEOM.append(dict(s=s, Phi=Phi, nf=nf, m=m, js=js, f=f, cnt=(KS >= 2) & ~notch(f), pos=pos, fam_ok={h: ~notch(h * f) for h in (3, 5, 7)}))
def heavy(g):
    ph = psi * g["s"]; ph = ph - ph.min(); keep = np.flatnonzero(ph < g["Phi"]); return keep, np.floor(ph[keep] * M).astype(np.int32)
# masking maps: true test i -> list of (wrong j, test ii) within TOL (k >= 2 only)
fw = np.array([[GEOM[j]["f"][ii] if KS[ii] >= 2 else np.nan for ii in range(NK)] for j in range(1, NW + 1)])
def near(fv, excl=None):
    out = []
    for i, f0 in enumerate(fv):
        d = np.abs(fw - f0) < TOL
        if excl is not None: d[excl] = False
        out.append(list(zip(*np.nonzero(d))))
    return out
MAP_T = near(GEOM[0]["f"]); MAP_L = [near(GEOM[j + 1]["f"], excl=j) for j in range(NW)]
MASKFRAC = float(np.mean([len(MAP_T[i]) > 0 for i in range(NK) if GEOM[0]["cnt"][i]]))
INJS = [tuple(float(v) for v in x.split(",")) for x in INJ.split(";")] if (INJ and __name__ == "__main__") else []
SQ = {}
for ki, k, amp, seed in INJS:
    ph0 = psi_all[V] / k + np.random.default_rng(int(seed)).uniform(0, 1)                      # TRUE clock (also in dry mode)
    SQ[int(ki)] = (amp * np.sign(np.sin(2 * np.pi * ph0))).astype(np.float32)
CORR = {ki: (Wall[:, ui] @ Wall[ki, ui]).astype(np.float32) for ki in SQ}                       # W_j . W_key over used bins
print(f"pmode backend {'NumPy' if CPU else 'CuPy'}; samples {T}, clock valid {NV} ({NV / T:.3f}); P_MEAN {P_MEAN:.1f} s; Phi {GEOM[0]['Phi']}, "
      f"nf {GEOM[0]['nf']}; counted k per key {int(GEOM[0]['cnt'].sum())}; masked fraction {MASKFRAC:.3f}; keys {a}:{b} ({NREAL} real); dry={DRY} ({'GOLF -1000.3 d shift' if DRYSHIFT else 'per-day phase' if DRY >= 0 else 'off'}); inj={INJS}; noise={NOISE}", flush=True)
def despread(Wc):
    S = xp.zeros((len(Wc), T), xp.float16); Wg = xp.asarray(Wc[:, ui])
    for a_ in range(0, T, BLOCK):
        Yb = xp.asarray(yblock(a_, min(BLOCK, T - a_))).astype(xp.float32); S[:, a_:a_ + len(Yb)] = (Wg @ Yb.T).astype(xp.float16); del Yb
    return S
def detrend(Sv):
    """in place, 32 keys at a time (float64 running sums)"""
    lo = xp.asarray(RLO); hi = xp.asarray(RHI); w = (hi - lo).astype(xp.float64)[None]
    for q in range(0, Sv.shape[0], 32):
        c = xp.concatenate([xp.zeros((min(32, Sv.shape[0] - q), 1)), xp.cumsum(Sv[q:q + 32].astype(xp.float64), 1)], 1)
        Sv[q:q + 32] -= ((c[:, hi] - c[:, lo]) / w).astype(xp.float32); del c
    return Sv
def pstat(P, pos, js, nf):
    """p at each position (KS) with its decoys (Test 20 rule: 0 < pos + j < len(P), |j| <= 0.15 pos)"""
    L = nf // 2 + 1; di = pos[:, None] + js[None, :]; ok = (di > 0) & (di < L) & (np.abs(js)[None, :] <= 0.15 * pos[:, None]) & (pos[:, None] < L)
    n = ok.sum(1).astype(np.float32); dix = xp.asarray(np.clip(di, 0, L - 1)); okx = xp.asarray(ok.astype(np.float32))
    null = (P[:, dix] * okx[None]).sum(2) / xp.maximum(xp.asarray(n), 1)[None]; r = P[:, xp.asarray(np.clip(pos, 0, L - 1))] / null
    p = (1 + r / xp.asarray(n)[None]) ** (-xp.asarray(n)[None]); return xp.where(xp.asarray((n >= 20) & (pos < L))[None], p, 1.0), r
def fold(Sd, g, fam=False):
    kp, ix = heavy(g); nk = len(kp)
    B = xsp.csr_matrix((xp.ones(nk, xp.float32), (xp.asarray(ix), xp.arange(nk, dtype=xp.int32))), shape=(g["Phi"] * M, nk)); keep = xp.asarray(kp)
    out, rk1, fp = [], [], []
    for q in range(0, Sd.shape[0], KF):
        Sb = (B @ Sd[q:q + KF][:, keep].T).T; P = xp.abs(xp.fft.rfft(xp.ascontiguousarray(Sb), n=g["nf"], axis=1)) ** 2; del Sb
        p, r = pstat(P, g["pos"][1], g["js"], g["nf"]); out.append(p); rk1.append(r[:, 0])
        if fam:
            pf = xp.full(p.shape, xp.inf)
            for h in (3, 5, 7):
                ph_, _ = pstat(P, g["pos"][h], g["js"], g["nf"]); pf = xp.minimum(pf, xp.where(xp.asarray(g["fam_ok"][h])[None], ph_, xp.inf))
            fp.append(pf)
        del P
    return xp.concatenate(out, 0), xp.concatenate(rk1, 0), (xp.concatenate(fp, 0) if fam else None)
H = (lambda v: v.get()) if not CPU else (lambda v: v)
def chunk(k0, k1, S16):
    t1 = time.time(); nk = k1 - k0
    Sd = S16[:, xp.asarray(V)].astype(xp.float32)
    for ki in SQ:
        cj = xp.asarray(CORR[ki][k0:k1]); Sd += cj[:, None] * xp.asarray(SQ[ki])[None, :]
    Sd = detrend(Sd)
    Pt, rk1, fam = fold(Sd, GEOM[0], fam=True); Pw = [fold(Sd, GEOM[j])[0] for j in range(1, NW + 1)]
    Pt, rk1, fam = H(Pt), H(rk1), H(fam); Pw = np.stack([H(x) for x in Pw], 1)                          # (nk, NW, NK)
    del Sd
    Lmin = np.full(Pt.shape, np.inf)
    for i in range(NK):
        for j, ii in MAP_T[i]: Lmin[:, i] = np.minimum(Lmin[:, i], Pw[:, j, ii])
    mask = Lmin < LINE_P; cnt = GEOM[0]["cnt"][None, :] & ~mask; Pc = np.where(cnt, Pt, np.inf)
    mi = np.argmin(Pc, 1); mv = Pc[np.arange(nk), mi]; minp = np.where(np.isfinite(mv), mv, 1.0); argk = KS[mi]
    sel = mask & GEOM[0]["cnt"][None, :] & (Pt < MASKSAVE)
    masked = [(int(k0 + k_), "pmode", int(KS[i_]), float(GEOM[0]["f"][i_] * 86400), float(Pt[k_, i_]), float(Lmin[k_, i_]), float(fam[k_, i_]))
              for k_, i_ in zip(*np.nonzero(sel))]
    loo = np.ones(NW); isreal = (np.arange(k0, k1) < NREAL)
    for j in range(NW):
        Lo = np.zeros((nk, NK), bool)
        for i in range(NK):
            for jj, ii in MAP_L[j][i]: Lo[:, i] |= Pw[:, jj, ii] < LINE_P
        cw = GEOM[j + 1]["cnt"][None, :] & ~Lo & isreal[:, None]
        if cw.any(): loo[j] = float(np.where(cw, Pw[:, j, :], np.inf).min())
    np.savez(f"{OUT}/pm_chunk_{k0:07d}_{k1:07d}.tmp.npz", k0=k0, k1=k1, minp=minp, argk=argk, ptrue=Pt.astype(np.float32), famp=fam.astype(np.float32),
             cnt=cnt, rk1=rk1.astype(np.float32), ncnt=cnt.sum(1), below=np.array([(Pc < 1e-2).sum(), (Pc < 1e-3).sum()]), total=int(cnt.sum()),
             loo=loo, nreal=NREAL, masked=np.array(masked, dtype=object), maskfrac=MASKFRAC)
    os.replace(f"{OUT}/pm_chunk_{k0:07d}_{k1:07d}.tmp.npz", f"{OUT}/pm_chunk_{k0:07d}_{k1:07d}.npz")   # atomic: a crash never leaves a "done" file
    if "--savepw" in sys.argv: np.save(f"{OUT}/pm_pw_{k0:07d}_{k1:07d}.npy", Pw.astype(np.float32))        # diagnostics only
    print(f"  keys {k0}-{k1 - 1}: {time.time() - t1:.0f} s; counted {int(cnt.sum())}; below 1e-2 {(Pc < 1e-2).sum()}, 1e-3 {(Pc < 1e-3).sum()}; "
          f"min p {minp.min():.2e}; masked strong {len(masked)}", flush=True)
if __name__ == "__main__":
    if not CPU: xp.fft.config.get_plan_cache().set_size(0)
    t0 = time.time()
    for r_ in range(a, b, KR16):
        r1 = min(b, r_ + KR16); subs = [(k0, min(r1, k0 + KD)) for k0 in range(r_, r1, KD)]
        todo = [(k0, k1) for k0, k1 in subs if not (os.path.exists(f"{OUT}/pm_chunk_{k0:07d}_{k1:07d}.npz") and os.path.getsize(f"{OUT}/pm_chunk_{k0:07d}_{k1:07d}.npz") > 0)]
        if not todo: continue
        t2 = time.time()
        if NOISE >= 0: S16 = xp.random.RandomState(NOISE * 1000003 + r_).standard_normal((r1 - r_, T), dtype=xp.float32).astype(xp.float16)
        else: S16 = despread(Wall[r_:r1])
        print(f"  {'noise' if NOISE >= 0 else 'despread'} {r_}-{r1 - 1}: {time.time() - t2:.0f} s", flush=True)
        for k0, k1 in todo:
            chunk(k0, k1, S16[k0 - r_:k1 - r_])
            if not CPU: xp.get_default_memory_pool().free_all_blocks()
        del S16
        if not CPU: xp.get_default_memory_pool().free_all_blocks()
    json.dump(dict(prep=PREP, keys=KEYS, dry=DRY, inj=INJ, done=time.strftime("%F %T"), seconds=time.time() - t0), open(f"{OUT}/pm_done_{a}_{b}.json", "w"))
    print(f"DONE {time.time() - t0:.0f} s", flush=True)
