#!/usr/bin/env python3
"""Test 2 series, D1 full year 2019 (D1_PREREG.txt; = prep_t2.py with the year file list): per 10-s bin and band, median over baselines (antennas 0-13) of
|V_XY|/sqrt(|V_XX||V_YY|) and |V_YX|/sqrt(|V_XX||V_YY|); solar scans only. -> ser_t2_2019.npz (kind waves: versions a/b;
daily fit + day notch; minbit 2 min; pmax 8 h)"""
import glob, os, numpy as np
from multiprocessing import Pool
def one(f):
    z = np.load(f)
    if str(z["source"]) != "Sun": return None
    V = z["V"]; N = z["n"]; ok = (z["bl"] < 14).all(1); V = V[:, ok]; N = N[:, ok]
    a = np.abs(V); good = (N > 0).all(2)[..., None] if False else (N[:, :, 0, :] > 0) & (N[:, :, 1, :] > 0)
    den = np.sqrt(a[:, :, 0, :] * a[:, :, 1, :])
    out = []
    for pi in (2, 3):
        r = np.where(good & (N[:, :, pi, :] > 0) & (den > 0), a[:, :, pi, :] / np.where(den > 0, den, 1), np.nan)
        out.append(np.nanmedian(r, axis=1))                                  # (n10, 4 bands)
    return z["t10"] - 2455197.5, np.concatenate(out, 1)                       # columns: XY b0..b3, YX b0..b3
fs = sorted(glob.glob(os.path.expanduser("~/eovsa/y2019s/red/*.npz")))
with Pool(16) as p: R = [r for r in p.map(one, fs, chunksize=16) if r is not None]
t = np.concatenate([r[0] for r in R]); X = np.concatenate([r[1] for r in R]); o = np.argsort(t); t, X = t[o], X[o]
_, u = np.unique(np.round(t * 8640).astype(np.int64), return_index=True); t, X = t[u], X[u]
bands = ["2.98", "5.51", "9.49", "15.50"]; names = [f"{p} {b} GHz" for p in ("XY", "YX") for b in bands]
np.savez(os.path.expanduser("~/newch/ser_t2_2019.npz"), t=t, R=X.astype(np.float32), names=np.array(names), kind="waves",
         daynotch=True, dailyfit=True, minbit=2 / 1440, pmax=8 / 24)
print(f"ser_t2: {len(R)} solar scans, {len(t)} 10-s bins, {t[0]:.2f}..{t[-1]:.2f} d; finite per series {np.isfinite(X).mean(0).round(3).tolist()}; medians {np.nanmedian(X, 0).round(3).tolist()}")
