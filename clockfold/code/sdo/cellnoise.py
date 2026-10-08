#!/usr/bin/env python3
"""How noisy is ONE tracked heliographic cell in AIA 171? The per-sample rms (after removing
each cell's own 1-day running mean) and the lag-1 correlation of cells tracked at the
Snodgrass rate through one disc passage (mu > 0.5), for 1-pixel (1.7 Mm) and 5x5-pixel
(8.7 Mm) cells. It converts these to the smallest modulation a single cell reaches at 5 sigma
in time T. White-noise extrapolation: an optimistic floor at long periods, where solar noise is red."""
import glob, os, sys, math, re, datetime as dt
import numpy as np
from astropy.io import fits
from scipy.ndimage import map_coordinates, uniform_filter1d
sys.argv = [sys.argv[0], sys.argv[1] if len(sys.argv) > 1 else "aia171_2014"]
import importlib.util
spec = importlib.util.spec_from_file_location("rc", os.path.expanduser("~/sdo/rotcontrol.py"))
D = sys.argv[1]; DEG = math.pi / 180
def w_syn(lat):
    s2 = np.sin(lat)**2; return 14.713 - 2.396 * s2 - 1.787 * s2 * s2 - 0.9856
def tstamp(f):
    m = re.search(r"AIA(\d{8})_(\d{4})_", os.path.basename(f)); return dt.datetime.strptime(m.group(1) + m.group(2), "%Y%m%d%H%M")
def load(f):
    h = fits.open(f); hd = h[1].header
    if hd.get("QUALITY", 0) != 0: return None
    im = h[1].data.astype(float); cx, cy = hd["CRPIX1"] - 1, hd["CRPIX2"] - 1
    R = hd["RSUN_OBS"] / hd["CDELT1"]; B0 = hd["CRLT_OBS"] * DEG
    yy, xx = np.indices(im.shape); r = np.hypot(xx - cx, yy - cy) / R
    im = np.where(im > 0, im, np.nan); bins = np.clip((r * 60).astype(int), 0, 59)
    prof = np.array([np.nanmedian(im[bins == b]) if np.any(bins == b) else np.nan for b in range(60)])
    return np.log(im / prof[bins]), cx, cy, R, B0
files = sorted(glob.glob(os.path.join(D, "AIA*.fits")))[:8 * 120]          # first 8 days, 12-min cadence
t0 = tstamp(files[0])
rng = np.random.default_rng(1)
NC = 400
lat = rng.uniform(-30, 30, NC) * DEG
dl0 = rng.uniform(-60, -40, NC) * DEG                                          # start east of centre, cross the disc
off = np.stack(np.meshgrid(np.arange(-2, 3), np.arange(-2, 3)), -1).reshape(-1, 2)
S1 = np.full((len(files), NC), np.nan); S5 = np.full((len(files), NC), np.nan)
for i, f in enumerate(files):
    fr = load(f)
    if fr is None: continue
    im, cx, cy, R, B0 = fr
    days = (tstamp(f) - t0).total_seconds() / 86400
    dl = dl0 + w_syn(lat) * days * DEG
    X = np.cos(lat) * np.sin(dl); Y = np.sin(lat) * math.cos(B0) - np.cos(lat) * np.cos(dl) * math.sin(B0)
    Z = np.sin(lat) * math.sin(B0) + np.cos(lat) * np.cos(dl) * math.cos(B0)
    px, py = cx + X * R, cy + Y * R; img = np.nan_to_num(im)
    v1 = map_coordinates(img, [py, px], order=1)
    v5 = np.mean([map_coordinates(img, [py + oy, px + ox], order=1) for ox, oy in off], 0)
    ok = Z > 0.5
    S1[i, ok] = v1[ok]; S5[i, ok] = v5[ok]
def stats(S):
    sig, rho = [], []
    for c in range(S.shape[1]):
        x = S[:, c]; g = np.isfinite(x)
        if g.sum() < 240: continue                                              # >= 2 days of track
        y = x[g]; r = y - uniform_filter1d(y, 120, mode="nearest")               # remove 1-day running mean
        sig.append(r.std()); rho.append(np.corrcoef(r[:-1], r[1:])[0, 1])
    return np.array(sig), np.array(rho)
tau = 12 / 60 / 24                                                              # days per sample
print(f"{len(files)} frames, {NC} cells tracked; fractional rms per 12-min sample (log intensity ~ fraction)")
for name, S in (("1 px  (1.7 Mm)", S1), ("5x5 px (8.7 Mm)", S5)):
    sig, rho = stats(S)
    for q, lab in ((25, "quiet quartile"), (50, "median cell"), (75, "active quartile")):
        s = np.percentile(sig, q); p = np.clip(np.median(rho), 0, 0.99)
        teff = tau * (1 + p) / (1 - p)                                           # effective independent-sample time
        row = []
        for T, duty in ((1, 1.0), (27, 1/3), (365, 1/3), (16 * 365.25, 1/3)):   # mu>0.5 is ~1/3 of each rotation
            row.append(5 * s * math.sqrt(teff / (T * duty)))
        print(f"  {name:16s} {lab:15s} rms {s:.3f}  lag-1 {p:.2f}  eps(5 sigma): 1 d {row[0]:.1e}  1 rot {row[1]:.1e}  1 yr {row[2]:.1e}  16 yr {row[3]:.1e}")
