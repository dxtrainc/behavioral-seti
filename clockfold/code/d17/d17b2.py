#!/usr/bin/env python3
"""D17 Part B2 (D17_PREREG.txt + AMENDMENT 1 items 2, 3, 5, 6): free-period harmonic sums on the uniform-time periodogram.
Usage: d17b2.py OUT.npz [--copy N]   (--copy N: scrambled copy N = each UT day's 2-min samples circularly shifted by an
independent uniform random number of bins, default_rng(1000 + N); used for the family-wise threshold)
Per series (TSI, BLUE, GREEN, RED), the same prep as B1 (2-min bins, 5-sigma clip per 27 d, 10-d / 1-d detrend branches),
gaps as zeros, mean removed; periodogram of each branch; each bin divided by the mean of its local decoys (+-5..60 bins);
for each fundamental f0 on the 1/T grid from 1/3.5 d to 72 c/d and K in 8..128: the sum over the K harmonics h f0 with
h f0 >= 1/3.5 d (period <= 3.5 d), h f0 <= Nyquist, masked harmonics dropped (branch per harmonic: 10-d if period > 1 d).
p = gamma (moments) fitted to the sums at all fundamentals of the same K in the same octave of f0.
Saved: per series and K the minimum p and its fundamental, and the full p arrays for the true data (not for copies)."""
import os, sys, math, time, importlib.util, numpy as np
from scipy.special import gammaincc
from scipy import fft as sfft
os.chdir(os.path.expanduser("~/d17")); OUT = sys.argv[1]; COPY = int(sys.argv[sys.argv.index("--copy") + 1]) if "--copy" in sys.argv else None
sys.argv = ["d17b.py", "/dev/null", "1"]
spec = importlib.util.spec_from_file_location("b1", "d17b.py"); b1 = importlib.util.module_from_spec(spec); spec.loader.exec_module(b1)
SER = b1.SER; KS = [8, 16, 32, 64, 128]; J = b1.J
DT = 2.0 / 1440.0                                                # 2-min grid, days
def grid(prep):
    tt, Y = prep; i = np.round((tt - b1.t2[0]) / DT).astype(np.int64); n = int(i.max()) + 1; out = {}
    for W in (10, 1):
        g = np.zeros(n); g[i] = Y[W] - Y[W].mean(); out[W] = g
    return i, n, out
def scramble(i, n, ys, copy):
    """each UT day's samples circularly shifted (within the day) by a random number of 2-min bins"""
    r = np.random.default_rng(1000 + copy); day = (b1.t2[0] + np.arange(n) * DT).astype(np.int64); out = {}
    starts = np.flatnonzero(np.r_[True, np.diff(day) != 0]); ends = np.r_[starts[1:], n]
    sh = r.integers(0, 720, len(starts))
    for W, g in ys.items():
        h = np.empty_like(g)
        for a, b, s in zip(starts, ends, sh): h[a:b] = np.roll(g[a:b], s)
        out[W] = h
    return out
def normspec(g):
    P = np.abs(sfft.rfft(g, workers=4))**2; n = len(P)
    c = np.concatenate([[0.0], np.cumsum(P)])                    # local decoy mean: bins +-5..60 around each bin
    def win(lo, hi):
        a = np.clip(np.arange(n) + lo, 0, n); b = np.clip(np.arange(n) + hi + 1, 0, n); return c[b] - c[a], (b - a)
    s1, n1 = win(-60, -5); s2, n2 = win(5, 60); mu = (s1 + s2) / np.maximum(n1 + n2, 1)
    return P / np.where(mu > 0, mu, np.nan)
def masks(f, T):
    tol = 2.0 / T
    return ((f >= 0.5) & (np.abs(f - np.round(f)) < tol)) | ((f > 1.0) & (np.abs(f - 2 * np.round(f / 2)) < 0.01)) | ((f >= 172.8) & (f <= 432.0))
def run_series(q):
    prep = b1.series(q); i, n, ys = grid(prep)
    if COPY is not None: ys = scramble(i, n, ys, COPY)
    T = n * DT; R = {W: normspec(g) for W, g in ys.items()}; nb = len(R[1]); f = np.arange(nb) / T
    bad = masks(f, T) | ~np.isfinite(R[1]) | ~np.isfinite(R[10])
    r = np.where(f > 1.0, R[1], R[10]); r = np.where(bad, 0.0, r); use = (~bad).astype(np.int32)
    i_lo, i_hi = int(math.ceil(T / 3.5)), int(math.floor(72.0 * T)); f0 = np.arange(i_lo, i_hi + 1)
    res = {}
    for K in KS:
        S = np.zeros(len(f0)); C = np.zeros(len(f0), np.int32)
        for h in range(1, K + 1):                                # harmonics h f0 (h starts at 1; f0 >= 1/3.5 d already)
            idx = f0 * h; ok = idx < nb; S[ok] += r[idx[ok]]; C[ok] += use[idx[ok]]
        p = np.ones(len(f0))
        oct_ = np.floor(np.log2(f0 / f0[0])).astype(int)
        for o in np.unique(oct_):                                # gamma by moments over the same octave
            s_ = (oct_ == o) & (C > 0); x = S[s_]; mu, v = x.mean(), x.var()
            if v > 0: p[s_] = gammaincc(mu * mu / v, x / (v / mu))
        res[K] = p
    return q, f0 / T, res
if __name__ == "__main__":
    t0 = time.time(); out = {}; mins = []; nt = n3 = n2 = 0
    for q in SER:
        q, f0, res = run_series(q)
        for K, p in res.items():
            nt += len(p); n3 += int(np.sum(p < 1e-3)); n2 += int(np.sum(p < 1e-2))
            j = int(np.argmin(p)); mins.append(p[j]); out[f"{q}_K{K}_min"] = (p[j], f0[j])
            if COPY is None: out[f"{q}_K{K}_p"] = p.astype(np.float32)
        print(f"{q}: " + "; ".join(f"K{K} min p {res[K].min():.2e} at {f0[int(np.argmin(res[K]))]:.5f} c/d" for K in KS), flush=True)
    ntests = sum(len(v) for k, v in out.items() if k.endswith("_p")) if COPY is None else None
    np.savez_compressed(OUT, minp=float(min(mins)), ntests=nt, nbelow3=n3, nbelow2=n2, f0=f0.astype(np.float32), copy=-1 if COPY is None else COPY,
                        **{k: np.asarray(v) for k, v in out.items()})
    print(f"B2 {'copy ' + str(COPY) if COPY is not None else 'TRUE DATA'}: overall min p {min(mins):.3e}"
          f"{'; tests ' + str(ntests) if ntests else ''}; {time.time()-t0:.0f} s", flush=True)
