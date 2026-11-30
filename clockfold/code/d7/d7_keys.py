#!/usr/bin/env python3
"""D7 key families (D7_PREREG.txt KEY FAMILIES; adapted from ~/eovsa/kf/kf_keys.py, the verified EOVSA generator).
Axis: x = lambda_R / lambda, lambda_R = 91.1267 nm (hydrogen ionisation edge). EVE bin k spans [lam_k - 0.01, lam_k + 0.01] nm,
i.e. x in [lambda_R/(lam_k+0.01), lambda_R/(lam_k-0.01)). A key W(x) gives each bin the MEAN of W over the bin's x-interval.
Chips of width w in {1/8, 1/16, 1/32, 1/64} start at x0 = 1 and run upward, inside the band of the bins used (x_hi = the
largest x of any used bin); a code of length L occupies [1, 1 + L w) and must fit below x_hi.
 F6 Legendre: chip i = +1 / -1 for nonzero quadratic residue / non-residue mod p, 0 for i = 0; every prime p >= 5 that fits,
    every cyclic shift, every chip width.
 F8 binary expansions (bit 1 -> +1, 0 -> -1) of the twelve constants of KEY_FAMILY_PREREG F8, fractional part, first L bits,
    physics constants limited to their reliable bits (1/alpha 37, m_p/m_e 40) and also their integer-part bits.
 F9 prime-indicator chips: +1 if i is prime else -1.
Zero-sum over the bins USED is applied by the caller (it depends on the segment's used mask). Identical vectors up to a positive
scale are counted once (lowest family first). Random keys: random_keys() - zero-sum +-1 chip keys matched in chip width, number of
chips and band extent to the real chip keys (D7 DECISION: 2,000)."""
import math, numpy as np
LAM_R = 91.1267
WIDTHS = (1 / 8, 1 / 16, 1 / 32, 1 / 64)
def bin_x_edges(lam, half=0.01):
    lam = np.asarray(lam, float); return LAM_R / (lam + half), LAM_R / (lam - half)          # (x_lo, x_hi) per bin
def chip_weights_loop(xlo, xhi, chips, w, x0=1.0):
    """reference implementation (loop over bins); kept to validate chip_weights"""
    chips = np.asarray(chips, float); out = np.zeros(len(xlo)); width = xhi - xlo
    a = np.floor((xlo - x0) / w).astype(int); b = np.floor((xhi - x0) / w).astype(int)
    for i in range(len(xlo)):
        for c in range(max(a[i], 0), min(b[i], len(chips) - 1) + 1):
            lo, hi = x0 + c * w, x0 + (c + 1) * w; ov = min(hi, xhi[i]) - max(lo, xlo[i])
            if ov > 0: out[i] += chips[c] * ov / width[i]
    return out
def chip_weights(xlo, xhi, chips, w, x0=1.0):
    """mean of the chip step function over each bin's [xlo, xhi): difference of its running integral F (piecewise linear,
    so F(x) = interp(x, chip boundaries, cumulative sums)), zero outside the code"""
    chips = np.asarray(chips, float); edges = x0 + w * np.arange(len(chips) + 1); F = np.concatenate([[0.0], np.cumsum(chips) * w])
    return (np.interp(xhi, edges, F) - np.interp(xlo, edges, F)) / (xhi - xlo)
def primes_upto(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for p in range(2, int(n**0.5) + 1):
        if s[p]: s[p * p::p] = False
    return [int(i) for i in np.flatnonzero(s)]
def legendre(p): qr = {(i * i) % p for i in range(1, p)}; return [0] + [1 if i in qr else -1 for i in range(1, p)]
def constants():
    import mpmath as mp
    mp.mp.dps = 80
    C = {"pi": mp.pi, "e": mp.e, "phi": (1 + mp.sqrt(5)) / 2, "sqrt2": mp.sqrt(2), "gamma": mp.euler, "zeta3": mp.zeta(3),
         "omega": mp.lambertw(1).real, "feig_delta": mp.mpf("4.669201609102990671853203820466"),
         "feig_alpha": mp.mpf("2.502907875095892822283902873218"), "conway": mp.mpf("1.303577269034296391257099112152")}
    return C, {"inv_alpha": (mp.mpf("137.035999084"), 37), "mp_me": (mp.mpf("1836.15267343"), 40)}
def frac_bits(x, n):
    import mpmath as mp
    f = x - mp.floor(x); out = []
    for _ in range(n): f *= 2; b = int(mp.floor(f)); out.append(b); f -= b
    return out
def chip_specs(x_hi):
    """every chip key as (family, name, w, chips) for a band reaching x_hi (no weights yet)"""
    out = []
    for w in WIDTHS:
        L = int(math.floor((x_hi - 1.0) / w + 1e-9))
        for p in [p for p in primes_upto(L) if p >= 5]:
            seq = legendre(p)
            for sh in range(p): out.append(("F6", f"F6 Legendre p={p} w=1/{round(1/w)} shift={sh}", w, seq[sh:] + seq[:sh]))
    C, PH = constants()
    for w in WIDTHS:
        L = int(math.floor((x_hi - 1.0) / w + 1e-9))
        for k, v in C.items(): out.append(("F8", f"F8 {k} w=1/{round(1/w)}", w, [1 if b else -1 for b in frac_bits(v, L)]))
        for k, (v, nrel) in PH.items():
            out.append(("F8", f"F8 {k} frac w=1/{round(1/w)}", w, [1 if b else -1 for b in frac_bits(v, min(L, nrel))]))
            ib = [int(c) for c in bin(int(math.floor(float(v))))[2:]][:L]
            out.append(("F8", f"F8 {k} int w=1/{round(1/w)}", w, [1 if b else -1 for b in ib]))
        pr = set(primes_upto(max(L, 2))); out.append(("F9", f"F9 primes w=1/{round(1/w)}", w, [1 if i in pr else -1 for i in range(L)]))
    return out
def build(lam, used):
    """weights [nkeys, nbins] for the bins of wavelength centres lam, zero-sum over used bins, de-duplicated."""
    xlo, xhi = bin_x_edges(lam); used = np.asarray(used, bool); x_top = float(xhi[used].max())
    names, fams, W, seen = [], [], [], set()
    for fam, name, w, chips in chip_specs(x_top):
        v = chip_weights(xlo, xhi, chips, w); v = np.where(used, v, 0.0)
        if np.count_nonzero(np.abs(v) > 1e-12) < 2: continue
        v[used] -= v[used].mean(); n = np.linalg.norm(v)
        if n < 1e-12: continue
        key = __import__('hashlib').sha1(np.round(v / n, 9).tobytes()).digest()          # dedupe by hash (memory-light)
        if key in seen: continue
        seen.add(key); names.append(name); fams.append(fam); W.append(v.astype(np.float32))
    return names, fams, np.array(W, dtype=np.float32), x_top
def random_keys(lam, used, specs, n=2000, seed=0):
    """zero-sum random +-1 chip keys matched to randomly drawn real chip specs (same w and number of chips)"""
    xlo, xhi = bin_x_edges(lam); used = np.asarray(used, bool); r = np.random.default_rng(seed); W = []
    while len(W) < n:
        fam, name, w, chips = specs[r.integers(len(specs))]
        v = chip_weights(xlo, xhi, r.choice([-1.0, 1.0], len(chips)), w); v = np.where(used, v, 0.0)
        if np.count_nonzero(np.abs(v) > 1e-12) < 2: continue
        v[used] -= v[used].mean()
        if np.linalg.norm(v) > 1e-12: W.append(v)
    return np.array(W)
if __name__ == "__main__":                                                # counts for the two EVE eras (nominal 0.02-nm grid)
    lam = 3.01 + 0.02 * np.arange(5200)
    for era, lo in (("MEGS-A+B (2010-2014), 6-106 nm", 6.0), ("MEGS-B only (after 2014-05-26), 33.33-106 nm", 33.33)):
        specs = chip_specs(float(bin_x_edges(lam)[1][(lam >= lo) & (lam <= 106.0)].max()))
        fam = {}
        for s in specs: fam[s[0]] = fam.get(s[0], 0) + 1
        print(f"{era}: chip specs {len(specs)} {fam}")
