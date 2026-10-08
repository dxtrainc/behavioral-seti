#!/usr/bin/env python3
"""GATE 1 of the resolved SDO search (paper Sec. 5.6d): the rotation control.

Recover the solar rotation rate from the AIA frames themselves. Pairs of frames `lag`
days apart are compared on a heliographic grid tracked at s x the Snodgrass-Ulrich
magnetic differential rotation (synodic). s = 0 is the Earth-fixed (detector) frame,
and s = 1 is the Sun. Surface-fixed structure correlates best at s = 1.

Criteria, fixed before running:
  (a) for every lag, the correlation peaks within s in [0.95, 1.05];
  (b) for every lag, corr(s=1) - corr(s=0) >= 0.2.
Both must hold. This is the control SOHO/LOI failed (Sec. 4.19).

Each frame is divided by its own median centre-to-limb profile first, so the limb
structure shared by all frames cannot correlate in the detector frame.
Usage: rotcontrol.py DIR [NDAYS=30] [PER_DAY=4]"""
import glob, os, sys, math, re, datetime as dt
import numpy as np
from astropy.io import fits
from scipy.ndimage import map_coordinates

D = sys.argv[1]; NDAYS = int(sys.argv[2]) if len(sys.argv) > 2 else 30
PER_DAY = int(sys.argv[3]) if len(sys.argv) > 3 else 4
DEG = math.pi / 180
def w_syn(lat):                     # Snodgrass & Ulrich 1990 magnetic, sidereal minus Earth's orbital rate, deg/day
    s2 = np.sin(lat)**2
    return 14.713 - 2.396 * s2 - 1.787 * s2 * s2 - 0.9856

def tstamp(f):
    m = re.search(r"AIA(\d{8})_(\d{4})_", os.path.basename(f))
    return dt.datetime.strptime(m.group(1) + m.group(2), "%Y%m%d%H%M")

files = sorted(glob.glob(os.path.join(D, "AIA*.fits")))
t0 = tstamp(files[0]); step = 24 / PER_DAY
pick = {}
for f in files:                     # one frame per slot of 24/PER_DAY hours
    t = tstamp(f); k = int(((t - t0).total_seconds() / 3600) // step)
    if k < NDAYS * PER_DAY and k not in pick: pick[k] = f

def load(f):
    h = fits.open(f); hd = h[1].header
    if hd.get("QUALITY", 0) != 0: return None
    im = h[1].data.astype(float)
    cx, cy = hd["CRPIX1"] - 1, hd["CRPIX2"] - 1
    R = hd["RSUN_OBS"] / hd["CDELT1"]; B0 = hd["CRLT_OBS"] * DEG
    yy, xx = np.indices(im.shape); r = np.hypot(xx - cx, yy - cy) / R
    im = np.where(im > 0, im, np.nan)
    bins = np.clip((r * 60).astype(int), 0, 59)             # median centre-to-limb profile, 60 radial bins
    prof = np.array([np.nanmedian(im[bins == b]) if np.any(bins == b) else np.nan for b in range(60)])
    im = np.log(im / prof[bins])
    return im, cx, cy, R, B0

def sample(fr, lat, dlon):
    im, cx, cy, R, B0 = fr
    X = np.cos(lat) * np.sin(dlon)
    Y = np.sin(lat) * math.cos(B0) - np.cos(lat) * np.cos(dlon) * math.sin(B0)
    Z = np.sin(lat) * math.sin(B0) + np.cos(lat) * np.cos(dlon) * math.cos(B0)
    v = map_coordinates(np.nan_to_num(im, nan=0.0), [cy + Y * R, cx + X * R], order=1)
    return np.where(Z > 0.5, v, np.nan)                     # mu > 0.5: keep away from the limb

LAT, DL = np.meshgrid(np.arange(-50, 50.01, 0.5) * DEG, np.arange(-45, 45.01, 0.5) * DEG, indexing="ij")
S = [0.0, 0.5, 0.8, 0.9, 0.95, 1.0, 1.05, 1.1, 1.2, 1.5]
LAGS = [1, 2, 4]
frames = {k: load(f) for k, f in sorted(pick.items())}
frames = {k: v for k, v in frames.items() if v is not None}
print(f"{len(frames)} frames from {len(files)} files, {NDAYS} d at {PER_DAY}/day, starting {t0}")
res = {}
for lag in LAGS:
    C = {s: [] for s in S}
    for k, a in frames.items():
        b = frames.get(k + lag * PER_DAY)
        if b is None: continue
        ia = sample(a, LAT, DL)
        for s in S:
            ib = sample(b, LAT, DL + s * w_syn(LAT) * lag * DEG)
            g = np.isfinite(ia) & np.isfinite(ib)
            if g.sum() > 1000: C[s].append(np.corrcoef(ia[g], ib[g])[0, 1])
    res[lag] = {s: (float(np.mean(v)), len(v)) for s, v in C.items() if v}
ok = True
print("\nmean correlation of frame pairs, tracked at s x differential rotation")
print("lag   " + "".join(f"s={s:<6}" for s in S))
for lag in LAGS:
    row = res[lag]; best = max(row, key=lambda s: row[s][0])
    a = 0.95 <= best <= 1.05; b = row[1.0][0] - row[0.0][0] >= 0.2
    ok &= a and b
    print(f"{lag} d   " + "".join(f"{row[s][0]:<8.3f}" for s in S) + f"  n={row[1.0][1]}  peak s={best}  {'ok' if a and b else 'FAIL'}")
print(f"\nGATE 1 (rotation control): {'PASS' if ok else 'FAIL'}")
