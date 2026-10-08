#!/usr/bin/env python3
"""Check for the RNAAS note (2026-10-01): the NoRP k = 1 decoy-ratio fold (fold_norp_pmode.py, M = 8 bins per p-mode cycle,
3-4 ten-second samples per bin) refolded with M = 64 (<= 1 sample per bin, COMMON_20_24 Amendment 3), identical data,
clock and cleaning. Reports the power ratio r and p = (1 + r/n)^-n at k = 1 for both binnings."""
import sys, os, math, numpy as np
RD = os.path.expanduser("~/radio/red"); sys.argv = ["fold_norp_pmode.py", RD, "8"]
sys.path.insert(0, os.path.expanduser("~/radio")); import fold_norp_pmode as F
from scipy.fft import next_fast_len
def fold_k1(y, cyc, M, PAD):
    ph = cyc - cyc.min(); Phi = int(math.floor(ph.max())); g = ph < Phi
    S = np.bincount(np.floor(ph[g] * M).astype(np.int64), weights=y[g], minlength=Phi * M)
    nf = next_fast_len(PAD * Phi * M); P = np.abs(np.fft.rfft(S, n=nf))**2; step = nf / (Phi * M); m = int(round(nf / M))
    js = [int(round(u * step)) for u in list(range(-60, -4)) + list(range(5, 61))]; js = [j for j in js if 0 < m + j < len(P) and abs(j) <= 0.15 * m]
    n = len(js); r = P[m] / P[[m + j for j in js]].mean(); return r, (1 + r / n) ** (-n)
import warnings; warnings.filterwarnings("ignore")
tg, phm, gapm = F.golf_full("MEAN"); _, ph1, gap1 = F.golf_full("PM1"); _, ph2, gap2 = F.golf_full("PM2")
t, L = F.load_norp(); inr = (t > tg[0]) & (t < tg[-1]); t, L = t[inr], L[inr]
idx = np.clip(np.round((t - tg[0]) * 86400 / F.DTG).astype(np.int64), 0, len(tg) - 1); okc = ~(gapm[idx] | gap1[idx] | gap2[idx])
PH = np.interp(t, tg, phm)
for q, fq in enumerate([1000, 2000, 3750, 9400]):
    g = okc & np.isfinite(L[:, q]); tt = t[g]; x = L[g, q]; yv = x - F.runmean(tt, x, 0.25)
    wi = np.floor(tt / 27.0).astype(np.int64); keep = np.ones(len(yv), bool)
    for w_ in np.unique(wi):
        m_ = wi == w_; r_ = yv[m_]; sg = 1.4826 * np.median(np.abs(r_ - np.median(r_))); keep[m_] = np.abs(r_) <= 5 * max(sg, 1e-12)
    gi = np.flatnonzero(g)[keep]; tt2 = t[gi]; x2 = L[gi, q]; y = x2 - F.runmean(tt2, x2, 0.25)
    out = []
    for M, PAD in ((8, 4), (64, 1)):
        r, p = fold_k1(y, PH[gi], M, PAD); out.append(f"M={M:2d}: ratio {r:6.2f} p {p:.1e}")
    z = 2 * np.mean(y * np.exp(-2j * np.pi * PH[gi])); s = np.std(y) * math.sqrt(2 / len(y))
    print(f"{fq:5d} MHz ({len(y)} bins): " + "   ".join(out) + f"   exact sum |z|/sigma {abs(z)/s:.2f}, amplitude {abs(z):.2e}, phase {np.degrees(np.angle(np.conj(z))) % 360:.0f} deg", flush=True)
