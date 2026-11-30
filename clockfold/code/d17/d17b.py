#!/usr/bin/env python3
"""D17 Part B1 (D17_PREREG.txt + D17_AMENDMENT1.txt): harmonic sums on the rotation clocks, VIRGO TSI + SPM.
Usage: d17b.py OUT.npz [NPROC]     env: D17_DRYSEED=n (random clock phase per UT day), D17_NMAXT (default 1000),
       D17_INJ="frame:clock:m:eps:phase_seed" (injection into the raw 1-min series of every series before everything).
Per series (TSI, BLUE, GREEN, RED) and clock (carr, eq, core, carrS, eqS, coreS) and clock rate (true, 40 wrong, NMAXT
max-T): fold the 2-min, clipped, detrended, mean-removed series (M = 40,960 bins/cycle over 7-smooth whole cycles, AMENDMENT 2); per harmonic k the power over its
local decoys (+-5..60 bins); for m = 1..8 and K = 8..128 the block of K consecutive harmonics of m from the first with period
<= 3.5 d (periods >= 20 min), masked harmonics dropped; p = gamma (moments) fitted to the 112 decoy-offset sums."""
import os, sys, math, time, numpy as np
from multiprocessing import Pool
from scipy.special import gammaincc
from scipy import fft as sfft
sys.path.insert(0, os.path.expanduser("~/radio")); import clocks_true as CT; from carrington import L0_deg
OUT = sys.argv[1]; NPROC = int(sys.argv[2]) if len(sys.argv) > 2 else 24
SER = ["TSI", "BLUE", "GREEN", "RED"]; CLK = ["carr", "eq", "core", "carrS", "eqS", "coreS"]
MS = list(range(1, 9)); KS = [8, 16, 32, 64, 128]
M = 40960; J = np.concatenate([np.arange(-60, -4), np.arange(5, 61)]); NJ = len(J)
PMIN_D, PMAX_D = 20 / 1440, 3.5
NMT = int(os.environ.get("D17_NMAXT", "1000")); DRYSEED = os.environ.get("D17_DRYSEED"); INJ = os.environ.get("D17_INJ")
rng0 = np.random.default_rng(11); SC = np.concatenate([[1.0], 1 + rng0.choice([-1, 1], 40) * rng0.uniform(0.015, 0.025, 40)])
r12 = np.random.default_rng(12); SC_MT = 1 + r12.choice([-1, 1], NMT) * r12.uniform(0.015, 0.025, NMT)
Z = np.load(os.path.expanduser("~/d17/virgo_1min.npz")); T1 = Z["t2010"]; N2 = len(T1) // 2
t2 = T1[:2 * N2].reshape(-1, 2).mean(1)

def runmean(tt, x, W):
    c = np.concatenate([[0], np.cumsum(x)]); lo = np.searchsorted(tt, tt - W / 2); hi = np.searchsorted(tt, tt + W / 2, side="right")
    return (c[hi] - c[lo]) / np.maximum(hi - lo, 1)

FRAMES = {}
def frame_bits(name):
    if name not in FRAMES:
        r = np.random.default_rng({"f62": 62, "f405": 405}[name]); barker = np.array([1, 1, 1, 1, 1, 0, 0, 1, 1, 0, 1, 0, 1])
        n = {"f62": 62, "f405": 405}[name]; FRAMES[name] = np.concatenate([barker, r.integers(0, 2, n - 13)])
    return FRAMES[name]

def series(name):
    x = Z[name].astype(np.float64)
    if INJ:                                                        # injection into the RAW 1-min series (before everything)
        fr, clk, m, eps, ps = INJ.split(":"); m, eps = int(m), float(eps)
        ph = clock_base(clk, T1, raw=True) * m + np.random.default_rng(int(ps)).uniform()
        bits = frame_bits(fr); x = x + eps * (2.0 * bits[np.floor((ph % 1.0) * len(bits)).astype(int)] - 1.0)
    x2 = np.nanmean(x[:2 * N2].reshape(-1, 2), 1)
    g = np.isfinite(x2); tt, xx = t2[g], x2[g]
    r1 = xx - runmean(tt, xx, 1.0); w = np.floor((tt - tt[0]) / 27.0).astype(int); keep = np.ones(len(tt), bool)
    for u in np.unique(w):                                         # 5-sigma (MAD) clip per 27 d on the 1-d residual
        s_ = w == u; med = np.median(r1[s_]); mad = 1.4826 * np.median(np.abs(r1[s_] - med))
        if mad > 0: keep[s_] &= np.abs(r1[s_] - med) <= 5 * mad
    tt, xx = tt[keep], xx[keep]
    return tt, {10: xx - runmean(tt, xx, 10.0), 1: xx - runmean(tt, xx, 1.0)}

_PHIC = {}
def clock_base(c, tt, raw=False):
    key = (len(tt), float(tt[0]), float(tt[-1]))
    if key not in _PHIC:
        L0 = L0_deg(tt); frac = (-L0 / 360.0) % 1.0; _PHIC[key] = frac + np.round(tt / 27.2753 - frac)
    B = CT.bases(tt, _PHIC[key] - _PHIC[key][0])[c]
    if DRYSEED and not raw:                                        # dry run: random clock phase per UT day
        d = np.floor(tt).astype(np.int64); U = np.random.default_rng(int(DRYSEED)).uniform(0, 1, d.max() - d.min() + 1)
        B = B + U[d - d.min()]
    return B

def smooth7(n):                                                   # largest 7-smooth integer <= n (AMENDMENT 2a)
    while True:
        x = n
        for f in (2, 3, 5, 7):
            while x % f == 0: x //= f
        if x == 1: return n
        n -= 1
def fold(y, ph):
    ph = ph - ph.min(); Phi = smooth7(int(math.floor(ph.max()))); keep = ph < Phi
    yk = y[keep] - y[keep].mean()                                  # C1: mean removed
    S = np.bincount(np.floor(ph[keep] * M).astype(np.int64), weights=yk, minlength=Phi * M)
    P = np.abs(sfft.rfft(S, workers=1))**2 / keep.sum(); return P, Phi

def kset(rate):                                                    # all harmonics in the 20 min - 3.5 d band
    k0 = max(1, math.ceil(1 / (PMAX_D * rate))); k1 = math.floor(1 / (PMIN_D * rate)); return np.arange(k0, k1 + 1)

def ratios(P, Phi, ks):
    m = ks * Phi; idx = m[:, None] + J[None, :]; ok = (idx % Phi != 0) & (idx > 0) & (idx < len(P))
    D = np.where(ok, P[np.clip(idx, 0, len(P) - 1)], np.nan); mu = np.nanmean(D, 1)
    return P[m] / mu, D / mu[:, None], ok.sum(1)

def harm(prep, c, s):
    """per-harmonic ratio r, decoy ratios rd (n x 112), single-harmonic p, frequency f for one clock rate"""
    tt, Y = prep; ph = clock_base(c, tt) * s; rate = CT.RATE[c] * s; ks = kset(rate)
    out_r, out_d, out_n = np.empty(len(ks)), np.empty((len(ks), NJ)), np.empty(len(ks))
    for W, sel in ((10, ks * rate < 1.0), (1, ks * rate >= 1.0)):
        if not sel.any(): continue
        P, Phi = fold(Y[W], ph); r, d, n = ratios(P, Phi, ks[sel]); out_r[sel], out_d[sel], out_n[sel] = r, d, n
    p1 = (1 + out_r / out_n) ** (-out_n)
    return ks, ks * rate, out_r, out_d, p1

TOL = None
def masked(f, L):
    m = ((f >= 0.5) & (np.abs(f - np.round(f)) < TOL)) | ((f > 1.0) & (np.abs(f - 2 * np.round(f / 2)) < 0.01)) | ((f >= 172.8) & (f <= 432.0))
    if L is not None and len(L):
        i = np.searchsorted(L, f); lo = L[np.clip(i - 1, 0, len(L) - 1)]; hi = L[np.clip(i, 0, len(L) - 1)]
        m |= np.minimum(np.abs(f - lo), np.abs(hi - f)) < TOL
    return m

def blocks(ks, f, r, d, L):
    """p-values of the 40 (m, K) harmonic-sum tests of one clock rate; NaN when nothing is left to sum"""
    out = np.full((len(MS), len(KS)), np.nan); cnt = ~masked(f, L); pos = {int(k): i for i, k in enumerate(ks)}
    for a, m in enumerate(MS):
        n0 = math.ceil(ks[0] / m) if ks[0] % m else ks[0] // m
        for b, K in enumerate(KS):
            idx = [pos[n * m] for n in range(n0, n0 + K) if n * m in pos]; idx = [i for i in idx if cnt[i]]
            if not idx: continue
            S = r[idx].sum(); Sd = d[idx].sum(0); Sd = Sd[np.isfinite(Sd)]
            mu, v = Sd.mean(), Sd.var()
            out[a, b] = float(gammaincc(mu * mu / v, S / (v / mu))) if v > 0 else np.nan
    return out

def job_wrong(args):
    q, c = args; prep = PREPS[q]; res = []
    for si, s in enumerate(SC[1:], 1):
        ks, f, r, d, p1 = harm(prep, c, s); res.append((si, ks, f, r.astype(np.float32), d.astype(np.float32), f[p1 < 1e-4]))
    return (q, c), res

def job_eval(args):
    q, c, scales, L = args; prep = PREPS[q]; out = []
    for s in scales:
        ks, f, r, d, p1 = harm(prep, c, s); out.append(blocks(ks, f, r, d, L))
    return (q, c), out

if __name__ == "__main__":
    t0 = time.time()
    PREPS = {q: series(q) for q in SER}
    span = max(PREPS[q][0][-1] - PREPS[q][0][0] for q in SER); TOL = 2.0 / span
    print(f"D17 B1 {'DRY seed ' + DRYSEED if DRYSEED else 'REGISTERED'}{' INJ ' + INJ if INJ else ''}; series " +
          ", ".join(f"{q} {len(PREPS[q][0])}" for q in SER) + f"; span {span:.0f} d; NMAXT {NMT}; prep {time.time()-t0:.0f} s", flush=True)
    with Pool(NPROC) as pool: WR = dict(pool.map(job_wrong, [(q, c) for q in SER for c in CLK]))
    print(f"wrong clocks folded {time.time()-t0:.0f} s", flush=True)
    LINES = {q: np.sort(np.concatenate([w[5] for c in CLK for w in WR[(q, c)]])) for q in SER}
    def lines_excl(q, sj): return np.sort(np.concatenate([w[5] for c in CLK for w in WR[(q, c)] if w[0] != sj]))
    # true clock and max-T clocks, masks from the 40 wrong clocks' lines
    scal = [1.0] + list(SC_MT); chunks = [scal[i:i + 50] for i in range(0, len(scal), 50)]
    with Pool(NPROC) as pool: EV = pool.map(job_eval, [(q, c, ch, LINES[q]) for q in SER for c in CLK for ch in chunks])
    TRUE = np.full((len(SER), len(CLK), len(MS), len(KS)), np.nan); MT = np.ones(NMT)
    it = iter(EV)
    for qi, q in enumerate(SER):
        for ci, c in enumerate(CLK):
            allp = []
            for ch in chunks: allp += next(it)[1]
            TRUE[qi, ci] = allp[0]; MT = np.minimum(MT, np.array([np.nanmin(a) if np.isfinite(a).any() else 1.0 for a in allp[1:]]))
    P = TRUE[np.isfinite(TRUE)]; thr = 0.01 / len(P)
    wmin = []                                                      # leave-one-out: each wrong clock with lines from the other 39
    for si in range(1, len(SC)):
        mp = 1.0
        for q in SER:
            L = lines_excl(q, si)
            for c in CLK:
                w = [x for x in WR[(q, c)] if x[0] == si][0]; b = blocks(w[1], w[2], w[3].astype(float), w[4].astype(float), L)
                if np.isfinite(b).any(): mp = min(mp, float(np.nanmin(b)))
        wmin.append(mp)
    wmin = np.sort(wmin); fires = int(np.sum(wmin < thr)); thr_emp = min(thr, wmin[1]); thr_reg = thr_emp if fires > 1 else thr
    mT = np.sort(MT); THR_MT = float(mT[max(int(round(0.01 * NMT)) - 1, 0)]); THR_DEC = min(THR_MT, thr_emp) if fires > 1 else THR_MT
    truemin = float(P.min()); rank = int(np.sum(mT < truemin))
    print(f"tests {TRUE.size}, counted {len(P)}; null check p<0.01 {100*np.mean(P<0.01):.2f}%, p<1e-3 {100*np.mean(P<1e-3):.3f}%; Bonferroni {thr:.2e}")
    print(f"leave-one-out: {fires}/40 wrong clocks fire; minima {', '.join(f'{x:.1e}' for x in wmin[:4])}")
    print(f"D17 B1 THRESHOLDS: registered {thr_reg:.3e}; max-T {THR_MT:.3e} (lowest {mT[0]:.1e}, median {np.median(mT):.1e}); DECISION {THR_DEC:.3e}; "
          f"true min p {truemin:.3e} (rank {rank} of {NMT}); passing decision {int(np.sum(P < THR_DEC))}, Bonferroni {int(np.sum(P < thr))}", flush=True)
    np.savez_compressed(OUT, TRUE=TRUE, P=P, wmin=wmin, fires=fires, thr=thr, thr_emp=thr_emp, thr_reg=thr_reg, mT=mT, THR_MT=THR_MT,
                        THR_DEC=THR_DEC, truemin=truemin, rank=rank, SER=SER, CLK=CLK, MS=MS, KS=KS, dry=bool(DRYSEED), inj=INJ or "")
    print(f"total {time.time()-t0:.0f} s", flush=True)
