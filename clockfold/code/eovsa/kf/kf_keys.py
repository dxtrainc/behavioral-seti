#!/usr/bin/env python3
"""Key families of KEY_FAMILY_PREREG.txt (+ Amendments 1-2), enumerated on EOVSA's 451 channels.
x = nu / nu_H (nu_H = 1420.405751768 MHz). A key is a weight function W(x); each channel gets the MEAN of W over its own
frequency range (edges = midpoints between channel centres). Zero-sum is applied later, per antenna/polarization, over the
channels actually used (Amendment 2). F10 (modular hopping) is time-dependent and is built in the fold from the F1 single-
harmonic keys; it is listed here only as metadata. Returns (names, families, W[nkeys, nch]) with identical weight vectors
(up to a positive scale) de-duplicated, keeping the lowest-numbered family (Amendment 1)."""
import math, numpy as np
from fractions import Fraction
NU_H = 1420.405751768e-3                                         # GHz
def edges(sfreq):
    s = np.asarray(sfreq, float); mid = 0.5 * (s[1:] + s[:-1])
    return np.concatenate([[s[0] - (mid[0] - s[0])], mid, [s[-1] + (s[-1] - mid[-1])]]) / NU_H
def overlap_weights(E, intervals):
    """mean over each channel [E_i, E_i+1) of W(x) = sum of value on [a, b)"""
    lo, hi = E[:-1], E[1:]; w = np.zeros(len(lo))
    for a, b, v in intervals:
        ov = np.clip(np.minimum(hi, b) - np.maximum(lo, a), 0, None); w += v * ov / (hi - lo)
    return w
def window_key(E, targets, halfw=1/32, vals=None):
    vals = np.ones(len(targets)) if vals is None else vals
    return overlap_weights(E, [(x - halfw, x + halfw, v) for x, v in zip(targets, vals)])
def chip_key(E, chips, w, x0=1.0):
    return overlap_weights(E, [(x0 + i * w, x0 + (i + 1) * w, c) for i, c in enumerate(chips)])
def primes_upto(n): return [p for p in range(2, n + 1) if all(p % q for q in range(2, int(p**0.5) + 1))]
def legendre(p): qr = {(i * i) % p for i in range(1, p)}; return [0] + [1 if i in qr else -1 for i in range(1, p)]
def frac_bits(x, n):
    f = x - math.floor(x); out = []
    for _ in range(n): f *= 2; b = int(f); out.append(b); f -= b
    return out
def int_bits(x): return [int(c) for c in bin(int(math.floor(x)))[2:]]
def constants():
    import mpmath as mp
    mp.mp.dps = 60
    C = {"pi": mp.pi, "e": mp.e, "phi": (1 + mp.sqrt(5)) / 2, "sqrt2": mp.sqrt(2), "gamma": mp.euler, "zeta3": mp.zeta(3),
         "omega": mp.lambertw(1).real}
    C = {k: float(v) if False else v for k, v in C.items()}
    lit = {"feig_delta": "4.669201609102990671853203820466", "feig_alpha": "2.502907875095892822283902873218",
           "conway": "1.303577269034296391257099112152"}
    for k, v in lit.items(): C[k] = mp.mpf(v)
    return C, {"inv_alpha": (mp.mpf("137.035999084"), 37), "mp_me": (mp.mpf("1836.15267343"), 40)}
def frac_bits_mp(x, n):
    import mpmath as mp
    f = x - mp.floor(x); out = []
    for _ in range(n): f *= 2; b = int(mp.floor(f)); out.append(b); f -= b
    return out
def build(sfreq):
    E = edges(sfreq); xmin, xmax = E[0], E[-1]; names, fams, W = [], [], []
    def add(fam, name, w):
        if np.count_nonzero(np.abs(w) > 1e-12) >= 2: names.append(name); fams.append(fam); W.append(w)
    H = [m for m in range(1, 13) if xmin <= m <= xmax]
    add("F1", "F1 integer harmonics", window_key(E, H))
    P = [2, 3, 5, 7, 11]
    for bits in range(16):                                     # sign patterns up to a global sign: first sign fixed +
        s = [1] + [1 if (bits >> i) & 1 else -1 for i in range(4)]; add("F2", f"F2 primes {s}", window_key(E, P, vals=s))
    add("F3", "F3 octaves", window_key(E, [1, 2, 4, 8]))
    add("F4", "F4 Fibonacci", window_key(E, [1, 2, 3, 5, 8]))
    for q in range(2, 8):
        for r in range(q):
            ms = [m for m in H if m % q == r]
            if ms: add("F5", f"F5 m={r} mod {q}", window_key(E, ms))
            mp_ = [m for m in ms if m in P]
            if mp_ and mp_ != ms: add("F5", f"F5 primes m={r} mod {q}", window_key(E, mp_))
    for w in (1.0, 0.5, 0.25, 0.125):
        L = int((xmax - 1.0) / w)
        for p in [p for p in primes_upto(L) if p >= 5]:
            seq = legendre(p)
            for sh in range(p):
                add("F6", f"F6 Legendre p={p} w={w} shift={sh}", chip_key(E, seq[sh:] + seq[:sh], w))
    RH = 3.28805e6                                             # GHz (Rydberg frequency, hydrogen, reduced mass)
    na = [n for n in range(40, 400) if xmin <= RH * (1 / n**2 - 1 / (n + 1)**2) / NU_H <= xmax]
    def rrl(ns): return overlap_weights(E, [(RH * (1 / n**2 - 1 / (n + 1)**2) / NU_H - 1e-4, RH * (1 / n**2 - 1 / (n + 1)**2) / NU_H + 1e-4, 1.0) for n in ns])
    add("F7", "F7 H n-alpha all", rrl(na)); add("F7", "F7 H n-alpha prime n", rrl([n for n in na if n in set(primes_upto(400))]))
    for q in (2, 3, 4):
        for r in range(q): add("F7", f"F7 H n-alpha n={r} mod {q}", rrl([n for n in na if n % q == r]))
    C, PH = constants()
    for w in (1.0, 0.5, 0.25, 0.125):
        L = int((xmax - 1.0) / w)
        for k, v in C.items():
            add("F8", f"F8 {k} w={w}", chip_key(E, [1 if b else -1 for b in frac_bits_mp(v, L)], w))
        for k, (v, nrel) in PH.items():
            add("F8", f"F8 {k} frac w={w}", chip_key(E, [1 if b else -1 for b in frac_bits_mp(v, min(L, nrel))], w))
            ib = int_bits(float(v)); add("F8", f"F8 {k} int w={w}", chip_key(E, [1 if b else -1 for b in ib[:L]], w))
        pr = set(primes_upto(L)); add("F9", f"F9 prime chips w={w}", chip_key(E, [1 if i in pr else -1 for i in range(L)], w))
    import mpmath as mp
    for k in ("phi", "sqrt2", "e", "pi", "zeta3", "feig_delta", "feig_alpha", "conway"):
        c = float(C[k]); xs = [c**j for j in range(0, 40) if xmin <= c**j <= xmax]; add("F11", f"F11 comb {k}", window_key(E, xs))
    for k, c in (("1/gamma", 1 / float(C["gamma"])), ("1/omega", 1 / float(C["omega"]))):
        xs = [c**j for j in range(0, 40) if xmin <= c**j <= xmax]; add("F11", f"F11 comb {k}", window_key(E, xs))
    def gpf(n):
        p, best = 2, 1
        while n > 1:
            while n % p == 0: best, n = p, n // p
            p += 1
        return best
    for q in range(1, 7):
        ns = [n for n in range(1, 200) if xmin <= n / q <= xmax]
        fam = {}
        for n in ns:
            m = n
            while m % 2 == 0: m //= 2
            fam.setdefault(m, []).append(n)
        for m, v in fam.items():
            if len(v) >= 2: add("F12a", f"F12a q={q} odd part {m}", window_key(E, [n / q for n in v]))
        prev = None
        for Pl in (3, 5, 7, 11):
            v = [n for n in ns if gpf(n) <= Pl]
            if 2 <= len(v) < len(ns) and v != prev: add("F12b", f"F12b q={q} {Pl}-limit", window_key(E, [n / q for n in v]))
            prev = v
        odd = [n for n in ns if n % 2]
        add("F12c", f"F12c q={q} square", window_key(E, [n / q for n in odd], vals=[1 / n for n in odd]))
        add("F12c", f"F12c q={q} sawtooth", window_key(E, [n / q for n in ns], vals=[1 / n for n in ns]))
        add("F12c", f"F12c q={q} triangle", window_key(E, [n / q for n in odd], vals=[(-1) ** ((n - 1) // 2) / n**2 for n in odd]))
        if q > 1: add("F12d", f"F12d q={q} series", window_key(E, [n / q for n in ns]))
    W = np.array(W)
    # de-duplicate identical vectors up to a positive scale (after zero-mean, the form they are used in)
    Z = W - W.mean(1, keepdims=True); nz = np.linalg.norm(Z, axis=1); keep, seen = [], []
    for i in range(len(W)):
        if nz[i] < 1e-12: continue
        u = Z[i] / nz[i]
        if any(np.dot(u, s_) > 1 - 1e-9 for s_ in seen): continue
        seen.append(u); keep.append(i)
    return [names[i] for i in keep], [fams[i] for i in keep], W[keep], len(W)
def random_keys(sfreq, n, seed=2026):
    """2000 random zero-sum keys matched to the families: half random +-1 chips on the registered chip grids and lengths,
    half random harmonic subsets on the registered harmonic grids (integers and n/q, q <= 6) with matched sizes."""
    E = edges(sfreq); xmin, xmax = E[0], E[-1]; r = np.random.default_rng(seed); out = []
    for i in range(n):
        if i % 2 == 0:
            w = r.choice([1.0, 0.5, 0.25, 0.125]); L = int((xmax - 1.0) / w); Lc = int(r.integers(5, L + 1))
            out.append(chip_key(E, list(r.choice([-1, 1], Lc)), w))
        else:
            q = int(r.integers(1, 7)); grid = [n_ / q for n_ in range(1, 200) if xmin <= n_ / q <= xmax]
            kk = int(r.integers(2, min(len(grid), 40) + 1)); xs = r.choice(grid, kk, replace=False)
            out.append(window_key(E, list(xs)))
    return np.array(out)
if __name__ == "__main__":
    import sys, collections
    sf = np.load(sys.argv[1])["sfreq"]
    names, fams, W, nraw = build(sf)
    print(f"channels {len(sf)} ({sf[0]:.3f}-{sf[-1]:.3f} GHz, x {sf[0]/NU_H:.3f}-{sf[-1]/NU_H:.3f}); keys {len(W)} after de-duplication of {nraw}")
    for f, c in sorted(collections.Counter(fams).items()): print(f"  {f:5s} {c}")
    R = random_keys(sf, 2000); print("random keys", R.shape)
    np.savez(sys.argv[2], W=W, names=np.array(names), fams=np.array(fams), R=R, sfreq=sf)
