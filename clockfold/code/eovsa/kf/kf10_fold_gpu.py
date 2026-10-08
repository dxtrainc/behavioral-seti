#!/usr/bin/env python3
"""Test 10 (incoherent 451-channel fold), KEY_FAMILY_PREREG.txt Amendment 2 + MASKED_CANDIDATE_PREREG.txt. GPU (CuPy) or CPU.
Every used channel of every antenna is folded on its own (rotation clocks: phase-binned FFT, M = 2048, local decoys
5 <= |j| <= 60; p-mode clock: Fourier sums at the fold_norp_pmode grid over the continuous GOLF phase); at each clock
harmonic the per-channel decoy ratios r_ch are SUMMED over channels and antennas (per polarization). Amendment 3: the same
sum is formed at every decoy frequency; per block (pol, clock, scale) a Gamma is fitted to the pooled decoy sums (each
divided by its channel count) by mean and variance, and p is its upper tail at the harmonic's sum (channel correlations
included). The p-mode fundamental k = 1 is reported, not counted. 40 wrong-rate clocks per clock give the line masks and
the leave-one-out calibration; the registered empirical-threshold rule applies. Decision rules are applied here too.
Usage: kf10_fold_gpu.py PREP.npz OUT.txt [--cpu] [--harm c:k,c:k]   (--harm: report only those tests; injection runs)"""
import sys, math, time, numpy as np
from scipy.stats import gamma as gdist
CPU = "--cpu" in sys.argv
if CPU:
    import numpy as xp, scipy.sparse as xsp
else:
    import cupy as xp, cupyx.scipy.sparse as xsp
PREP, OUT = sys.argv[1:3]
HARM = sys.argv[sys.argv.index("--harm") + 1] if "--harm" in sys.argv else None
M = 2048; J = np.concatenate([np.arange(-60, -4), np.arange(5, 61)]); PMIN, PMAX = 1.28 / 24, 8 / 24; NOTCH, SIDDAY = 2.5 / 27, 0.99727
rng0 = np.random.default_rng(11); SC = np.concatenate([[1.0], 1 + rng0.choice([-1, 1], 40) * rng0.uniform(0.015, 0.025, 40)])
W_CARR, W_EQ, W_CORE = 14.1844, 14.713, 430e-9 * 86400 * 360
RATE = {"carr": 1 / 27.2753, "eq": (W_EQ - 0.9856) / 360, "core": (W_CORE - 0.9856) / 360, "carrS": W_CARR / 360, "eqS": W_EQ / 360, "coreS": W_CORE / 360}
def ks_for(c): k = np.arange(8, 1001); P = 1 / (k * RATE[c]); return k[(P >= PMIN) & (P <= PMAX)]
t0 = time.time(); Z = np.load(PREP); t = Z["t"]; Yrot, Ypm, used, psi, pok = Z["Yrot"], Z["Ypm"], Z["used"], Z["psi"], Z["pok"]
BASE = {c: Z[f"base_{c}"] for c in RATE}; A = Yrot.shape[1]; T = len(t); span = t[-1] - t[0]; TOL = 2.0 / span
log = open(OUT, "w")
def say(s): print(s, flush=True); log.write(s + "\n"); log.flush()
say(f"Test 10: backend {'NumPy' if CPU else 'CuPy'}; {T} minutes; antennas {A}; used series per pol {int(used[:, 0].sum())} / {int(used[:, 1].sum())}; dry={bool(Z['dry'])}")
def rot_ratios(Ya, base, ks):
    """(Cu, nk) decoy ratios for the columns of Ya (T x Cu) at harmonics ks of the clock phase base"""
    ph = base - base.min(); Phi = int(math.floor(ph.max())); keep = np.flatnonzero(ph < Phi)
    idx = np.floor(ph[keep] * M).astype(np.int64); nb = Phi * M
    B = xsp.csr_matrix((xp.ones(len(keep), xp.float32), (xp.asarray(idx), xp.asarray(np.arange(len(keep))))), shape=(nb, len(keep)))
    Sb = B @ Ya[xp.asarray(keep)]                                                  # (nb, Cu)
    P = xp.abs(xp.fft.rfft(Sb, axis=0))**2                                         # (nb/2+1, Cu)
    m = ks * Phi; jj = m[:, None] + J[None, :]; ok = (jj % Phi != 0) & (jj > 0) & (jj < P.shape[0])
    okd = xp.asarray(ok.astype(np.float32))[:, :, None]; D = P[xp.asarray(np.clip(jj, 0, P.shape[0] - 1))] * okd   # (nk, nJ, Cu)
    null = D.sum(1) / xp.asarray(np.maximum(ok.sum(1), 1))[:, None]
    rd = xp.where(okd > 0, D / null[:, None, :], xp.nan)                             # decoy ratios (nk, nJ, Cu)
    return (P[xp.asarray(np.minimum(m, P.shape[0] - 1))] / null).T, xp.transpose(rd, (2, 0, 1)), Phi   # (Cu, nk), (Cu, nk, nJ)
def pm_grid(Phi):
    from scipy.fft import next_fast_len
    Mb, PAD = 8, 4; nf = next_fast_len(PAD * Phi * Mb); step = nf / (Phi * Mb); out = []
    for k in range(1, 23):
        if Phi / k < 20: continue
        m = int(round(nf / (Mb * k))); js = [int(round(u * step)) for u in list(range(-60, -4)) + list(range(5, 61))]
        js = [j for j in js if 0 < m + j and abs(j) <= 0.15 * m]
        if len(js) >= 20: out.append((k, m * Mb / nf, [(m + j) * Mb / nf for j in js]))
    return out
def pm_ratios(Yc, cyc, grid):
    """(Cu, nbits) ratios for complex columns Yc (T' x Cu)"""
    out, outd = [], []; cyc_d = xp.asarray(cyc); nJ = max(len(g[2]) for g in grid)
    for k, f0, fd in grid:
        E = xp.exp(-2j * np.pi * cyc_d[:, None] * xp.asarray(np.array([f0] + fd))[None, :]).astype(xp.complex64)
        Pw = xp.abs(Yc.T @ E)**2; mu = Pw[:, 1:].mean(1); out.append(Pw[:, 0] / mu)
        d = xp.full((Pw.shape[0], nJ), xp.nan, xp.float32); d[:, :len(fd)] = Pw[:, 1:] / mu[:, None]; outd.append(d)
    return xp.stack(out, 1), xp.stack(outd, 1)                                        # (Cu, nbits), (Cu, nbits, nJ)
tonp = (lambda a: a) if CPU else xp.asnumpy
SUM, NCH, DS, DN = {}, {}, {}, {}
def acc(key, r, rd):
    for d, v in ((SUM, tonp(xp.nansum(r, 0))), (NCH, tonp(xp.isfinite(r).sum(0))), (DS, tonp(xp.nansum(rd, 0))), (DN, tonp(xp.isfinite(rd).sum(0)))):
        d[key] = d.get(key, 0) + v
for p in range(2):
    for a in range(A):
        u = used[a, p]
        if u.sum() < 10: continue
        Ya = xp.asarray(np.nan_to_num(Yrot[:, a, p, :][:, u], nan=0.0).astype(np.float32))
        for c in RATE:
            ks = ks_for(c)
            for si, sc in enumerate(SC):
                r, rd, Phi = rot_ratios(Ya, BASE[c] * sc, ks)
                if Phi < 2: continue
                acc(("rot", p, c, si), r, rd); del r, rd
        del Ya
        vv = np.flatnonzero(pok); Yc = xp.asarray(np.nan_to_num(Ypm[vv][:, a, p, :][:, u], nan=0.0).astype(np.complex64))
        for si, sc in enumerate(SC):
            cyc = psi[vv] * sc; cyc = cyc - cyc.min(); grid = pm_grid(int(math.floor(cyc.max())))
            r, rd = pm_ratios(Yc, cyc, grid); acc(("pm", p, "pmode", si), r, rd); del r, rd
        del Yc
    say(f"  pol {'XY'[p]} folded ({time.time()-t0:.0f} s)")
bits = np.array([g[0] for g in pm_grid(int(math.floor(psi[pok].max() - psi[pok].min())))])
PVC = {}
def pv(key):                                                                       # Amendment 3: Gamma fitted to the decoy sums
    if key not in PVC:
        n = DN[key]; x = (DS[key] / np.where(n > 0, n, np.nan)).ravel(); x = x[np.isfinite(x) & (n.ravel() > 0)]
        mu, v = x.mean(), x.var(); a = mu * mu / v; s = SUM[key] / NCH[key]
        PVC[key] = gdist.sf(s, a, scale=v / mu); FIT[key] = (a, len(x))
    return PVC[key]
FIT = {}
import os
if os.environ.get("KF10_DUMP"):                                                    # cross-check: every p-value of every block
    np.savez(os.environ["KF10_DUMP"], **{"|".join(map(str, k)): pv(k) for k in SUM}); say("dumped p-values")
def freqs(kind, c, si): return (ks_for(c) * SC[si] * RATE[c]) if kind == "rot" else (SC[si] / bits)
def daynotch(f): a_ = np.abs(f - np.round(f)); b_ = np.abs(f - np.round(f * SIDDAY) / SIDDAY); return (np.minimum(a_, b_) < NOTCH) & (f > 0.5)
if HARM:                                                                           # injection runs: only the injected tests
    for hk in HARM.split(","):
        c, k = hk.split(":"); k = int(k); kind = "pm" if c == "pmode" else "rot"
        ks = list(bits) if kind == "pm" else list(ks_for(c)); i = ks.index(k)
        say(f"INJ {c} k={k}: p(XX, YY) = {pv((kind, 0, c, 0))[i]:.2e} {pv((kind, 1, c, 0))[i]:.2e}")
    sys.exit(0)
blocks = [(kind, p, c) for (kind, p, c, si) in SUM if si == 0]
def lines(kind, p, c, excl=None):
    L, Lp = [], []
    for si in range(1, len(SC)):
        if si == excl or (kind, p, c, si) not in SUM: continue
        pp = pv((kind, p, c, si)); f = freqs(kind, c, si); s = pp < 1e-4; L += list(f[s]); Lp += list(pp[s])
    return np.array(L), np.array(Lp)
def counted(kind, p, c, si=0, excl=None):
    f = freqs(kind, c, si); L, _ = lines(kind, p, c, excl); tol = TOL if kind == "rot" else 2.0 / 25000
    near = (np.min(np.abs(L[:, None] - f[None, :]), 0) < tol) if len(L) else np.zeros(len(f), bool)
    notch = daynotch(f) if kind == "rot" else np.zeros(len(f), bool)
    return ~notch & ~near, near & ~notch
allp, meta = [], []
for kind, p, c in blocks:
    cm, _ = counted(kind, p, c); pp = pv((kind, p, c, 0)); ks = bits if kind == "pm" else ks_for(c)
    if kind == "pm": cm = cm & (ks >= 2)                                            # k = 1 reported, not counted
    say(f"  block {kind} pol{'XY'[p]} {c}: fitted Gamma shape {FIT[(kind, p, c, 0)][0]:.1f} from {FIT[(kind, p, c, 0)][1]} decoy sums (independent channels would give ~{int(np.median(NCH[(kind, p, c, 0)]))})")
    allp.append(pp[cm]); meta += [(kind, p, c, int(k)) for k in ks[cm]]
P = np.concatenate(allp); thr = 0.01 / len(P)
say(f"tests counted {len(P)}; Bonferroni p < {thr:.2e}; null check p<0.01 {100*np.mean(P<0.01):.2f}%  p<1e-3 {100*np.mean(P<1e-3):.3f}%")
wmin = []
for si in range(1, len(SC)):
    mm = 1.0
    for kind, p, c in blocks:
        if (kind, p, c, si) not in SUM: continue
        cm, _ = counted(kind, p, c, si=si, excl=si); pp = pv((kind, p, c, si))
        if kind == "pm": cm = cm & (bits >= 2)
        if cm.any(): mm = min(mm, float(pp[cm].min()))
    wmin.append(mm)
wmin = np.sort(wmin); fires = int(np.sum(wmin < thr))
say(f"leave-one-out: {fires}/40 wrong clocks fire; lowest {', '.join(f'{x:.1e}' for x in wmin[:3])}")
if fires > 1: thr = min(thr, wmin[1]); say(f"  -> EMPIRICAL threshold {thr:.2e} (pre-registered rule)")
for i in np.argsort(P)[:10]:
    kind, p, c, k = meta[i]; say(f"  {P[i]:.2e}  {c:6s} pol{'XY'[p]} k={k:4d}  {'PASSES' if P[i] < thr else ''}")
nm, flagged = 0, []
for kind, p, c in blocks:
    _, near = counted(kind, p, c); pp = pv((kind, p, c, 0)); f = freqs(kind, c, 0); L, Lp = lines(kind, p, c)
    if kind == "pm": near = near & (bits >= 2)
    for i in np.flatnonzero(near & (pp < thr)):
        nm += 1; nb_ = np.abs(L - f[i]) < (TOL if kind == "rot" else 2.0 / 25000)
        if nb_.any() and pp[i] <= 1e-3 * Lp[nb_].min(): flagged.append((pp[i], c, p, i))
say(f"MASKED (Test 26): {nm} true tests below the threshold removed by line masks; masked candidates: {len(flagged)}")
say(f"final threshold {thr:.2e}; tests passing: {int(np.sum(P < thr))}; DONE {time.time()-t0:.0f} s")
