#!/usr/bin/env python3
"""Test 4 series (prereg/TEST4_PREREG.txt): ln R = ln[F(nu1)/F(nu2)] - ln[E(l1)/E(l2)] at 1 minute, 12 series
(NoRP 9.4/3.75, 3.75/1.0; RSTN 8800/4995, 15400/8800) x (He II 30.4/Ly-a, C II 133.5/Ly-a, Si IV 140.5/Ly-a);
GOES-16 XRS flare minutes dropped. Clock-free. -> ser_t4.npz (kind goes, minbit 10 min, pmax 8 h)"""
import os, glob, numpy as np, pandas as pd
B = os.path.expanduser("~/newch"); RAD = os.path.expanduser("~/radio"); LN10 = np.log(10.0)
def mkey(t): return np.floor(np.asarray(t, float) * 1440 + 1e-6).astype(np.int64)
# EUV colours (log10 -> ln), flare-masked minutes already NaN for He II rule
E = np.load(f"{B}/ser_euvs.npz"); en = [str(x) for x in E["names"]]; ek = mkey(E["t"])
EUV = {lab: (ek, E["R"][:, en.index(nm)].astype(float) * LN10) for lab, nm in
       (("HeII304/Lya", "log irr_304/Ly-a"), ("CII1335/Lya", "log irr_1335/Ly-a"), ("SiIV1405/Lya", "log irr_1405/Ly-a"))}
# XRS flare mask (Test 21 rule), per minute
X = np.load(f"{B}/xrs_g16.npz"); xt = X["t"]; xb = X["xrsb"].astype(float); xb[xb <= 0] = np.nan; g = np.isfinite(xb)
q10 = np.full(len(xb), np.nan); q10[g] = pd.Series(xb[g], index=pd.to_datetime(xt[g], unit="D", origin="2010-01-01")).rolling("1D", center=True, min_periods=10).quantile(0.1).to_numpy()
bad = g & (xb > 2 * q10); tb = xt[bad]; i = np.searchsorted(tb, xt)
near = np.minimum(np.abs(xt - tb[np.clip(i - 1, 0, len(tb) - 1)]), np.abs(tb[np.clip(i, 0, len(tb) - 1)] - xt)) <= 30 / 1440
FLARE = np.unique(mkey(xt[near])); print("flare minutes", len(FLARE), flush=True)
# NoRP colours at 1 min (ln), >= 30 unflagged seconds per frequency
NK, NV = [], []
for f in sorted(glob.glob(f"{RAD}/red/norp_*.npz")):
    y = int(f[-8:-4])
    if y < 2017: continue
    z = np.load(f); k = mkey(z["t"]); x = np.where(z["flag"], np.nan, z["logI"]).astype(float); u, inv = np.unique(k, return_inverse=True)
    M = np.full((len(u), 4), np.nan)
    for q in range(4):
        ok = np.isfinite(x[:, q]); c = np.bincount(inv[ok], minlength=len(u)); s_ = np.bincount(inv[ok], weights=x[ok, q], minlength=len(u))
        M[:, q] = np.where(c >= 30, s_ / np.maximum(c, 1), np.nan)
    NK.append(u); NV.append(M)
NK = np.concatenate(NK); NV = np.concatenate(NV)                    # columns 1.0, 2.0, 3.75, 9.4 GHz
RADIO = {"NoRP 9.4/3.75": (NK, NV[:, 3] - NV[:, 2]), "NoRP 3.75/1.0": (NK, NV[:, 2] - NV[:, 0])}
# RSTN colours: same site, same minute; sites merged by averaging
Rz = np.load(f"{RAD}/rstn1min.npz"); fr = list(Rz["freqs"])
def rstn_colour(f1, f2):
    a, b = fr.index(f1), fr.index(f2); out = []
    for site in range(len(Rz["sites"])):
        ta, va, sa = Rz[f"t{a}"], Rz[f"v{a}"], Rz[f"s{a}"]; tb_, vb, sb = Rz[f"t{b}"], Rz[f"v{b}"], Rz[f"s{b}"]
        ma, mb = (sa == site) & (ta > 2590), (sb == site) & (tb_ > 2590)
        ka, kb = mkey(ta[ma]), mkey(tb_[mb]); kk, ia, ib = np.intersect1d(ka, kb, return_indices=True)
        out.append(pd.Series(va[ma][ia].astype(float) - vb[mb][ib].astype(float), index=kk))
    s_ = pd.concat(out).groupby(level=0).mean(); return s_.index.to_numpy(np.int64), s_.to_numpy()
RADIO["RSTN 8800/4995"] = rstn_colour(8800.0, 4995.0); RADIO["RSTN 15400/8800"] = rstn_colour(15400.0, 8800.0)
# combine on common minutes
allk = np.unique(np.concatenate([v[0] for v in RADIO.values()])); allk = allk[np.isin(allk, EUV["HeII304/Lya"][0])]
allk = allk[~np.isin(allk, FLARE)]
def onk(k, v):
    i = np.searchsorted(k, allk); i = np.clip(i, 0, len(k) - 1); return np.where(k[i] == allk, v[i], np.nan)
ek_sorted = np.argsort(EUV["HeII304/Lya"][0])
cols, names = [], []
for rl, (rk, rv) in RADIO.items():
    o = np.argsort(rk); rr = onk(rk[o], rv[o])
    for el, (kk, ev) in EUV.items():
        o2 = np.argsort(kk); cols.append(rr - onk(kk[o2], ev[o2])); names.append(f"{rl} - {el}")
R = np.stack(cols, 1).astype(np.float32); keep = np.isfinite(R).any(1); t = (allk[keep] + 0.5) / 1440.0; R = R[keep]
np.savez(f"{B}/ser_t4.npz", t=t, R=R, names=np.array(names), kind="goes", minbit=10 / 1440, pmax=8 / 24)
print(f"ser_t4: {len(t)} minutes {t[0]:.0f}-{t[-1]:.0f}; valid per series {np.isfinite(R).sum(0).tolist()}")
