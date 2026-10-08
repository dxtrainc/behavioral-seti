#!/usr/bin/env python3
"""[POST-HOC p-mode power dump copy] [INJECTION copy = hercules kf_fold_gpu.py used for the Q2 injections: + KF_KEYSEL, key chunk 800; maths identical] Test 11 (key families) fold, KEY_FAMILY_PREREG.txt + Amendments 1-2. GPU (CuPy) or CPU (NumPy) backend, identical maths.
Per polarization: despread every key per antenna (zero-sum over that antenna's used channels), combine antennas with
inverse-variance weights per key; fold each key series on the six rotation clocks (true-orbit synodic + sidereal; bits
1.3-8 h; phase-binned FFT, M = 2048, local decoys 5 <= |j| <= 60, p = (1 + r/n)^-n) with 40 wrong-rate clocks each, and
on the GOLF p-mode clock (bits k = 2..22 at the fold_norp_pmode frequency grid, evaluated as a Fourier sum over the
continuous phase; 40 wrong-rate p-mode clocks). Real keys and 2000 random keys go through the identical pipeline.
Usage: kf_fold_gpu.py PREP.npz KEYS.npz OUT.npz [--cpu] [--nkeys N] [--nt N]   (the last two: subset for validation)"""
import sys, math, time, numpy as np
CPU = "--cpu" in sys.argv
if CPU:
    import numpy as xp
    import scipy.sparse as xsp
else:
    import cupy as xp
    import cupyx.scipy.sparse as xsp
def arg(name, default):
    return int(sys.argv[sys.argv.index(name) + 1]) if name in sys.argv else default
PREP, KEYS, OUT = sys.argv[1:4]; NKEYS = arg("--nkeys", 0); NT = arg("--nt", 0)
M = 2048; J = np.concatenate([np.arange(-60, -4), np.arange(5, 61)]); PMIN, PMAX = 1.28 / 24, 8 / 24; NOTCH = 2.5 / 27; SIDDAY = 0.99727
rng0 = np.random.default_rng(11); SC = np.concatenate([[1.0], 1 + rng0.choice([-1, 1], 40) * rng0.uniform(0.015, 0.025, 40)])
W_CARR, W_EQ, W_CORE = 14.1844, 14.713, 430e-9 * 86400 * 360
RATE = {"carr": 1 / 27.2753, "eq": (W_EQ - 0.9856) / 360, "core": (W_CORE - 0.9856) / 360, "carrS": W_CARR / 360, "eqS": W_EQ / 360, "coreS": W_CORE / 360}
def ks_for(c): k = np.arange(8, 1001); P = 1 / (k * RATE[c]); return k[(P >= PMIN) & (P <= PMAX)]
t0 = time.time()
Z = np.load(PREP); K = np.load(KEYS)
t = Z["t"]; Yrot = Z["Yrot"]; Ypm = Z["Ypm"]; used = Z["used"]; psi = Z["psi"]; pok = Z["pok"]
if NT: t, Yrot, Ypm, psi, pok = t[:NT], Yrot[:NT], Ypm[:NT], psi[:NT], pok[:NT]
BASE = {c: Z[f"base_{c}"][:len(t)] for c in RATE}
Wall = np.vstack([K["W"], K["R"]]).astype(np.float32); NREAL = len(K["W"])
if NKEYS: Wall = np.vstack([K["W"][:NKEYS], K["R"][:NKEYS]]).astype(np.float32); NREAL = NKEYS
import os
if os.environ.get("KF_KEYSEL"):                                   # injection runs: fold only the selected real keys
    sel = [int(x) for x in os.environ["KF_KEYSEL"].split(",")]; Wall = K["W"][sel].astype(np.float32); NREAL = len(sel)
NK, T = len(Wall), len(t); A = Yrot.shape[1]
print(f"backend {'NumPy' if CPU else 'CuPy'}; keys {NREAL} real + {NK - NREAL} random; {T} minutes; antennas {A}; dry={bool(Z['dry'])}", flush=True)
def despread(Y, p, kchunk):
    """keys x time for polarization p, antennas combined with inverse-variance weights per key"""
    num = xp.zeros((len(kchunk), T), xp.float32); den = xp.zeros((len(kchunk), T), xp.float32)
    for a in range(A):
        u = used[a, p]
        if u.sum() < 10: continue
        Ya = xp.asarray(np.nan_to_num(Y[:, a, p, :][:, u], nan=0.0))                 # (T, Cu)
        valid = xp.asarray(np.isfinite(Y[:, a, p, :][:, u]).any(1).astype(np.float32))
        Wz = xp.asarray(Wall[kchunk][:, u]); Wz = Wz - Wz.mean(1, keepdims=True)
        Sa = Wz @ Ya.T                                                              # (keys, T)
        var = (Sa * Sa * valid[None]).sum(1) / xp.maximum(valid.sum(), 1)
        w = 1.0 / xp.maximum(var, 1e-12)
        num += w[:, None] * Sa; den += w[:, None] * valid[None]
    return num / xp.maximum(den, 1e-12)
def rot_fold(S, base):
    """p-values (keys, nk) at the clock harmonics for one clock phase base (already scaled)"""
    ph = base - base.min(); Phi = int(math.floor(ph.max())); keep = ph < Phi
    idx = np.floor(ph[keep] * M).astype(np.int64); nb = Phi * M
    B = xsp.csr_matrix((xp.ones(int(keep.sum()), xp.float32), (xp.asarray(idx), xp.asarray(np.arange(int(keep.sum()))))), shape=(nb, int(keep.sum())))
    Sb = (B @ S[:, xp.asarray(np.flatnonzero(keep))].T).T                           # (keys, nb)
    P = xp.abs(xp.fft.rfft(Sb, axis=1))**2
    return P, Phi
def rot_p(P, Phi, ks):
    m = ks * Phi; idx = m[:, None] + J[None, :]; ok = (idx % Phi != 0) & (idx > 0) & (idx < P.shape[1])
    idxc = np.clip(idx, 0, P.shape[1] - 1); okx = xp.asarray(ok.astype(np.float32))
    null = (P[:, xp.asarray(idxc)] * okx[None]).sum(2) / xp.asarray(np.maximum(ok.sum(1), 1))[None]
    n = xp.asarray(ok.sum(1).astype(np.float64))[None]; r = P[:, xp.asarray(np.minimum(m, P.shape[1] - 1))] / null
    return (1 + r / n) ** (-n)
def pm_grid(Phi):
    from scipy.fft import next_fast_len
    Mb, PAD = 8, 4; nf = next_fast_len(PAD * Phi * Mb); step = nf / (Phi * Mb); out = []
    for k in range(1, 23):
        if Phi / k < 20: continue
        m = int(round(nf / (Mb * k))); js = [int(round(u * step)) for u in list(range(-60, -4)) + list(range(5, 61))]
        js = [j for j in js if 0 < m + j and abs(j) <= 0.15 * m]
        if len(js) >= 20: out.append((k, m * Mb / nf, [(m + j) * Mb / nf for j in js]))
    return out
def pm_p(Sc, cyc, grid):
    """p-values (keys, nbits) for the p-mode clock: Fourier sums over the continuous phase at the fold_norp_pmode grid"""
    out = []
    cyc_d = xp.asarray(cyc)
    for k, f0, fd in grid:
        fr = xp.asarray(np.array([f0] + fd))
        E = xp.exp(-2j * np.pi * cyc_d[:, None] * fr[None, :]).astype(xp.complex64)  # (T', 1 + nd)
        Pw = xp.abs(Sc @ E)**2; DUMP[f'{CUR[0]}|{CUR[1]}|{k}'] = np.asarray(Pw if CPU else xp.asnumpy(Pw)); DUMP[f'fr|{CUR[0]}|{CUR[1]}|{k}'] = np.array([f0] + list(fd))
        r = Pw[:, 0] / Pw[:, 1:].mean(1); n = len(fd); out.append((1 + r / n) ** (-n))
    return xp.stack(out, 1)
res = {}; DUMP = {}; CUR = [0, 0]
for p in range(2):
    for kc0 in range(0, NK, 800):
        kchunk = np.arange(kc0, min(NK, kc0 + 800))
        S = despread(Yrot, p, kchunk)
        for c in RATE:
            ks = ks_for(c)
            for si, sc in enumerate(SC):
                P, Phi = rot_fold(S, BASE[c] * sc)
                if Phi < 2: continue
                pv = rot_p(P, Phi, ks); res.setdefault(("rot", p, c, si), []).append(xp.asnumpy(pv).astype(np.float32) if not CPU else pv.astype(np.float32))
        del S
        S = despread(Ypm, p, kchunk); vv = np.flatnonzero(pok); Sc = S[:, xp.asarray(vv)].astype(xp.complex64); del S
        for si, sc in enumerate(SC):
            CUR[0], CUR[1] = p, si; cyc = psi[vv] * sc; Phi = int(math.floor(cyc.max() - cyc.min())); grid = pm_grid(Phi)
            pv = pm_p(Sc, cyc - cyc.min(), grid); res.setdefault(("pm", p, "pmode", si), []).append(xp.asnumpy(pv).astype(np.float32) if not CPU else pv.astype(np.float32))
        del Sc
        print(f"  pol {p} keys {kc0}-{kchunk[-1]} done ({time.time()-t0:.0f} s)", flush=True)
out = {}
for key, lst in res.items(): out["|".join(map(str, key))] = np.vstack(lst)
grid_k = [g[0] for g in pm_grid(int(math.floor(psi[pok].max() - psi[pok].min())))]
np.savez_compressed(OUT, nreal=NREAL, nkeys=NK, SC=SC, pm_bits=np.array(grid_k), span=float(t[-1] - t[0]),
                    **{f"ks_{c}": ks_for(c) for c in RATE}, **{f"rate_{c}": RATE[c] for c in RATE}, **out)
np.savez(OUT + ".pmdump.npz", **DUMP); print(f"DONE {time.time()-t0:.0f} s -> {OUT} (+ pmdump)", flush=True)
