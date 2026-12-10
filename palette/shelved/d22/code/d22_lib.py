#!/usr/bin/env python3
"""D22 library: epoch table of the D20 pass-K sample and the per-transit scored value.
x = (G magnitude - the star's median) / (1.4826 x median absolute deviation); transits with |x| >= 5 dropped; stars with
fewer than 30 transits not scored; x then centred on the mean of the kept transits (a skewed x has a non-zero mean).
Arrays are in (star, time) order; ptr[i]:ptr[i+1] are the transits of star i."""
import os, numpy as np
H = os.path.expanduser; DIR = H("~/d22")
MIN_TR = 30; CLIP = 5.0


def geom():
    return np.load(H("~/d20/geom/K/prep.npz"), allow_pickle=True)


def standardise(m):
    """m: magnitudes of one star -> (x, median, scale); x is NaN for clipped transits"""
    med = np.median(m); md = max(1.4826 * np.median(np.abs(m - med)), 1e-4); v = (m - med) / md; v[np.abs(v) >= CLIP] = np.nan
    return v - np.nanmean(v), med, md


def epochs():
    cache = os.path.join(DIR, "x_K.npz")
    if os.path.exists(cache):
        C = np.load(cache); return {k: C[k] for k in C.files}
    Z = geom(); NS = len(Z["sid"]); C = np.load(os.path.join(DIR, "ep_K.npz")); star, t, f = C["star"], C["t"], C["f"].astype("f8")
    ok = np.isfinite(t) & (f > 0); star, t, f = star[ok], t[ok], f[ok]; o = np.lexsort((t, star)); star, t, f = star[o], t[o], f[o]
    ptr = np.searchsorted(star, np.arange(NS + 1)); mag = -2.5 * np.log10(f); x = np.full(len(t), np.nan); med = np.full(NS, np.nan); sc = np.full(NS, np.nan)
    for i in range(NS):
        a, b = ptr[i], ptr[i + 1]
        if b - a >= MIN_TR:
            x[a:b], med[i], sc[i] = standardise(mag[a:b])
    E = dict(star=star.astype(np.int32), t=t, mag=mag, x=x, ptr=ptr, med=med, sc=sc); np.savez(cache, **E); return E
