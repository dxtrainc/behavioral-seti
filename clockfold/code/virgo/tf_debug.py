#!/usr/bin/env python3
"""Helioseismic transfer function test, as TRANSFER_FN_PREREG.txt (sha256 c96686f6..., 2026-09-28T14:18).
Usage: tf_test.py   (run in ~/virgo; needs ~/radio for fold_norp_pmode.py and carrington.py)"""
import os, sys, math, time, numpy as np
from astropy.io import fits
from scipy.fft import next_fast_len
sys.argv = ["fold_norp_pmode.py", os.path.expanduser("~/radio/red"), "8"]
sys.path.insert(0, os.path.expanduser("~/radio"))
import fold_norp_pmode as F
from carrington import L0_deg
BAND = (2.4e-3, 3.9e-3); DT = 60.0; ALPHA = 0.01
D2010 = lambda s: (np.datetime64(s) - np.datetime64("2010-01-01T00:00:00")).astype("timedelta64[ms]").astype(float) / 86400e3
V0 = D2010("1996-01-23T00:00:04.460"); G0 = D2010("1996-04-11T00:00:00"); TSPLIT = D2010("2009-01-01T00:00:00")
RATE = {"carr": 1 / 27.2753, "eq": (14.713 - 0.9856) / 360.0, "core": (430e-9 * 86400 * 360 - 0.9856) / 360.0}
rng = np.random.default_rng(11); SC = np.concatenate([[1.0], 1 + rng.choice([-1, 1], 40) * rng.uniform(0.015, 0.025, 40)])
M = 16384; J = np.concatenate([np.arange(-60, -4), np.arange(5, 61)])
def runmean(tt, x, W):
    c = np.concatenate([[0], np.cumsum(x)]); lo = np.searchsorted(tt, tt - W / 2); hi = np.searchsorted(tt, tt + W / 2, side="right")
    return (c[hi] - c[lo]) / np.maximum(hi - lo, 1)
def analytic(x, valid):
    x0 = np.where(valid, x - np.mean(x[valid]), 0.0); n = len(x0); nf = next_fast_len(n); f = np.fft.fftfreq(nf, DT)
    w = np.clip(np.minimum((np.abs(f) - BAND[0]) / 2e-4 + 0.5, (BAND[1] - np.abs(f)) / 2e-4 + 0.5), 0, 1)
    X = np.fft.fft(x0, nf) * w; X[f < 0] = 0; X[f > 0] *= 2; return np.fft.ifft(X)[:n]
# ---------------- data ----------------
t0 = time.time()
spm = {c: fits.open(f"VIRGO-SPM-{c}-L2-MISSIONLONG.fits")[0].data for c in ("GREEN", "RED", "BLUE")}
tV = V0 + spm["GREEN"][:, 0] / 86400.0
g20 = fits.open("GOLF_26y_MEAN.fits")[0].data.astype(float); ggap = g20 == 0
j = np.round((tV - G0) * 86400 / 20.0).astype(np.int64); inr = (j >= 1) & (j < len(g20) - 1)
tV = tV[inr]; j = j[inr]
vok = ~(ggap[j - 1] | ggap[j] | ggap[j + 1]); V = (g20[j - 1] + g20[j] + g20[j + 1]) / 3.0
I = {c: spm[c][inr, 1] for c in spm}
print(f"grid {len(tV)} x 60 s, {tV[0]:.1f} to {tV[-1]:.1f} d since 2010; GOLF valid {vok.mean():.3f}", flush=True)
Va = analytic(V, vok)
def transfer(Ic, Iok, Vok=vok):
    both = Iok & Vok; near = np.convolve((~both).astype(float), np.ones(31), mode="same") > 0; ok = both & ~near
    Ia = analytic(Ic, Iok); c = Ia * np.conj(Va); w = np.abs(Va)**2
    t = tV[ok]; u = c[ok] / runmean(t, w[ok], 1.0); H0 = c[ok].sum() / w[ok].sum()
    rot = np.exp(-1j * np.angle(H0)); return t, (u * rot).real, (u * rot).imag, H0, ok, Ia
Iok = {c: np.isfinite(I[c]) for c in I}
t, a, q, H0, OK, IaG = transfer(np.where(Iok["GREEN"], I["GREEN"], 0), Iok["GREEN"])
Hs = np.abs(H0)
# positive control: significance of H0 from its scatter across days
day = np.floor(t).astype(np.int64); ud, inv = np.unique(day, return_inverse=True)
Hd = (np.bincount(inv, weights=a) + 1j * np.bincount(inv, weights=q)) / np.bincount(inv)
print(f"_PC: transfer function GREEN |H0| = {Hs:.3f} ppm per m/s, phase {math.degrees(np.angle(H0)):.1f} deg; "
      f"daily in-phase mean {Hd.real.mean():.3f} +- {Hd.real.std()/math.sqrt(len(Hd)):.4f} ({Hd.real.mean()/(Hd.real.std()/math.sqrt(len(Hd))):.0f} sigma), {len(Hd)} days", flush=True)
for c in ("RED", "BLUE"):
    _, _, _, Hc, _, _ = transfer(np.where(Iok[c], I[c], 0), Iok[c]); print(f"   {c}: |H0| {abs(Hc):.3f} ppm per m/s, phase {math.degrees(np.angle(Hc)):.1f} deg")

for name, arr in (("V", V), ("Va", Va), ("IaG", IaG), ("t", t), ("a", a), ("q", q)):
    arr = np.asarray(arr); bad = ~np.isfinite(arr); print(name, arr.shape, "non-finite:", int(bad.sum()), "first at", (int(np.flatnonzero(bad)[0]) if bad.any() else None))
print("g20 NaN:", int(np.isnan(g20).sum()), "g20 zeros:", int((g20 == 0).sum()))
both = Iok["GREEN"] & vok; near = np.convolve((~both).astype(float), np.ones(31), mode="same") > 0; ok = both & ~near
w = np.abs(Va)**2; rm_ = runmean(tV[ok], w[ok], 1.0); bad = ~np.isfinite(a)
print("runmean at bad points: min", np.nanmin(rm_[bad]) if bad.any() else None, " w there:", np.nanmin(w[ok][bad]) if bad.any() else None,
      " c there:", np.abs((IaG * np.conj(Va))[ok][bad]).max() if bad.any() else None)
tb = tV[ok][bad]; print("bad times (days since 2010): first", tb[:3], "last", tb[-3:], " contiguous days:", np.unique(np.floor(tb))[:10])
print("V values at bad points: min/max", V[ok][bad].min(), V[ok][bad].max(), " I values:", I["GREEN"][ok][bad][:5])
