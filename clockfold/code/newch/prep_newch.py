#!/usr/bin/env python3
"""Series for Tests 20, 21, 23 (prereg/TEST2*_PREREG.txt, COMMON_20_24.txt + Amendments 1-2), clock-free.
 waves: 16 bands (8 log-spaced on RAD1 50-1040 kHz, 8 on RAD2 1.075-13.825 MHz); a band = median over its channels of
        log10 E_VOLTAGE per minute; channels non-finite in > 50% of minutes dropped.                -> ser_waves.npz
 xrs16/xrs18: log10 xrsb, log10 xrsa, log10(xrsa/xrsb) at 10 s; flare mask: xrsb > 2 x its 1-d running 10th percentile,
        widened by 30 min each side (masked -> NaN).                                                  -> ser_xrsNN.npz
 euvs:  log10 of 8 channels + 7 log ratios to Ly-alpha; flare mask: He II 30.4 > 1.5 x its 1-d running 10th pct, +-30 min
                                                                                                      -> ser_euvs.npz
Times: days since 2010-01-01 UTC.  Usage: prep_newch.py waves|xrs16|xrs18|euvs"""
import sys, glob, os, numpy as np, pandas as pd
B = os.path.expanduser("~/newch"); W = sys.argv[1]
def idx(t): return pd.to_datetime(t, unit="D", origin="2010-01-01")
def roll_q(t, x, q, win="1D"):
    g = np.isfinite(x); out = np.full(len(x), np.nan)
    out[g] = pd.Series(x[g], index=idx(t[g])).rolling(win, center=True, min_periods=10).quantile(q).to_numpy(); return out
def widen(t, bad, half_d):
    """mask every point within half_d of a bad point"""
    tb = t[bad]
    if not len(tb): return bad
    i = np.searchsorted(tb, t); lo = np.abs(t - tb[np.clip(i - 1, 0, len(tb) - 1)]); hi = np.abs(tb[np.clip(i, 0, len(tb) - 1)] - t)
    return np.minimum(lo, hi) <= half_d
if W == "waves":
    fs = sorted(glob.glob(f"{B}/waves_*.npz")); fin = np.zeros(512); tot = 0
    for f in fs:
        X = np.load(f)["X"][:, :512]; fin += np.isfinite(X).sum(0); tot += len(X)
    good = fin / tot >= 0.5
    fr = np.concatenate([20 + 4 * np.arange(256), 1075 + 50 * np.arange(256)])          # kHz
    e1 = np.geomspace(50, 1040, 9); e2 = np.geomspace(1075, 13825, 9); bands = []
    for lo_, hi_, off in [(e1[i], e1[i + 1], 0) for i in range(8)] + [(e2[i], e2[i + 1], 256) for i in range(8)]:
        ch = np.flatnonzero((fr >= lo_) & (fr <= hi_ + 1e-9) & good & (np.arange(512) >= off) & (np.arange(512) < off + 256))
        bands.append((lo_, hi_, ch))
    T, R = [], []
    for f in fs:
        Z = np.load(f); X = Z["X"][:, :512]
        R.append(np.stack([np.nanmedian(X[:, ch], 1) if len(ch) else np.full(len(X), np.nan) for _, _, ch in bands], 1).astype(np.float32)); T.append(Z["t"])
        print(" ", os.path.basename(f), len(X), flush=True)
    t = np.concatenate(T); R = np.concatenate(R); o = np.argsort(t, kind="stable"); t, R = t[o], R[o]
    names = [f"{'RAD1' if i < 8 else 'RAD2'} {lo_:.0f}-{hi_:.0f} kHz ({len(ch)} ch)" for i, (lo_, hi_, ch) in enumerate(bands)]
    np.savez(f"{B}/ser_waves.npz", t=t, R=R, names=np.array(names), kind="waves", minbit=10 / 1440)
    print("waves:", len(t), "minutes;", names, "; finite per band", np.isfinite(R).mean(0).round(3))
elif W in ("xrs16", "xrs18"):
    Z = np.load(f"{B}/xrs_g{W[3:]}.npz"); t = Z["t"]; a = Z["xrsa"].astype(float); b = Z["xrsb"].astype(float)
    a[a <= 0] = np.nan; b[b <= 0] = np.nan
    q10 = roll_q(t, b, 0.1); flare = widen(t, np.isfinite(b) & (b > 2 * q10), 30 / 1440)
    R = np.stack([np.log10(b), np.log10(a), np.log10(a / b)], 1); R[flare] = np.nan
    np.savez(f"{B}/ser_{W}.npz", t=t, R=R.astype(np.float32), names=np.array(["log xrsb 1-8 A", "log xrsa 0.5-4 A", "log xrsa/xrsb"]), kind="goes", minbit=2 / 1440)
    print(f"{W}: {len(t)} bins; flare-masked {flare.mean():.3f}; finite per series {np.isfinite(R).mean(0).round(3)}")
elif W in ("euvs", "euvs18"):
    G = "18" if W == "euvs18" else "16"; Z = np.load(f"{B}/euvs_g{G}.npz"); t = Z["t"]; X = Z["X"].astype(float); nm = [str(s) for s in Z["names"]]
    X[X <= 0] = np.nan; L = np.log10(X); ly = nm.index("irr_1216"); he = nm.index("irr_304")
    q10 = roll_q(t, X[:, he], 0.1); flare = widen(t, np.isfinite(X[:, he]) & (X[:, he] > 1.5 * q10), 30 / 1440)
    rat = [i for i in range(len(nm)) if i != ly]
    R = np.concatenate([L, L[:, rat] - L[:, [ly]]], 1); R[flare] = np.nan
    names = [f"log {n}" for n in nm] + [f"log {nm[i]}/Ly-a" for i in rat]
    np.savez(f"{B}/ser_{W}.npz", t=t, R=R.astype(np.float32), names=np.array(names), kind="goes", minbit=10 / 1440)
    print(f"euvs: {len(t)} minutes; flare-masked {flare.mean():.3f}; finite per series {np.isfinite(R).mean(0).round(3)}")
