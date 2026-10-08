#!/usr/bin/env python3
"""Build 1-minute series from the reduced radio files (2026-09-26), one per frequency, all sites and years joined.
Input: red/rstn_<site>_<year>.npz (reduce_rstn.py) or red/norp_<year>.npz (reduce_norp.py).
A minute's value is the mean of its unflagged, finite 1-s log fluxes, kept when >= 30 of them exist.
Output npz: for each frequency index q: t<q> (days since 2010-01-01, minute centres), v<q> (float32 log flux),
s<q> (int8 site index); plus freqs, sites.
Usage: radio_1min.py rstn|norp|norpv RED_DIR OUT.npz"""
import glob, os, re, sys
import numpy as np
src, rd, out = sys.argv[1:4]
if src == "rstn":
    sites = ["learmonth", "palehua", "sagamore-hill", "san-vito"]; key = "logF"
    files = [(si, f) for si, s in enumerate(sites) for f in sorted(glob.glob(os.path.join(rd, f"rstn_{s}_*.npz")))]
else:                                                         # norp: log flux; norpv: V/I (NORP_VI_PREREG.txt)
    sites = ["nobeyama"]; key = "vfrac" if src == "norpv" else "logI"
    files = [(0, f) for f in sorted(glob.glob(os.path.join(rd, "norp_*.npz")))]
acc = None; freqs = None
for si, f in files:
    z = np.load(f); t = z["t"]; L = z[key]; F = z["flag"]
    if freqs is None:
        freqs = z["freqs_mhz"] if src == "rstn" else z["freqs_ghz"] * 1000; acc = [[] for _ in freqs]
    mi = np.floor(t * 1440).astype(np.int64)
    for q in range(len(freqs)):
        g = np.isfinite(L[:, q]) & ~F[:, q]
        if g.sum() < 30: continue
        m = mi[g]; x = L[g, q].astype(float)
        u, inv, cnt = np.unique(m, return_inverse=True, return_counts=True)
        s = np.bincount(inv, weights=x); ok = cnt >= 30
        acc[q].append(((u[ok] + 0.5) / 1440.0, (s[ok] / cnt[ok]).astype(np.float32), np.full(ok.sum(), si, np.int8)))
    print(f"{os.path.basename(f)}: {len(t)} s", flush=True)
res = {"freqs": np.asarray(freqs, float), "sites": np.array(sites)}
for q in range(len(freqs)):
    if not acc[q]: continue
    t = np.concatenate([a[0] for a in acc[q]]); o = np.argsort(t, kind="stable")
    res[f"t{q}"] = t[o]; res[f"v{q}"] = np.concatenate([a[1] for a in acc[q]])[o]; res[f"s{q}"] = np.concatenate([a[2] for a in acc[q]])[o]
    print(f"{freqs[q]:.0f} MHz: {len(t)} minutes ({len(t)/1440:.0f} d), sites {np.bincount(res[f's{q}'], minlength=len(sites)).tolist()}", flush=True)
np.savez(out, **res)
