#!/usr/bin/env python3
"""FINE-GRID variant (2026-09-25): 2.5-deg Carrington cells (48 x 144, lat -60..60), otherwise identical.
Reduce AIA synoptic frames to what the clock search needs, once:
  t      days since the first frame's midnight
  crln   Carrington longitude of disc centre (CRLN_OBS): the MEASURED rotation phase
  crlt   B0 (CRLT_OBS)
  disc   disc-integrated brightness (sum over r < 1, per second of exposure)
  cell   48 x 144 Carrington grid (2.5 deg; lat -60..60) of mean log(I / centre-to-limb profile), mu > 0.3
  mu     mu at each cell centre (nan when not visible)
  tobs   exact exposure time (header DATE-OBS), days since t0; the filename time is rounded to the minute
Usage: reduce_frames.py INDIR OUT.npz [NPROC]"""
import glob, os, sys, math, re, datetime as dt
import numpy as np
from astropy.io import fits
from scipy.ndimage import map_coordinates
from multiprocessing import Pool
DEG = math.pi / 180
IND, OUT = sys.argv[1], sys.argv[2]; NP = int(sys.argv[3]) if len(sys.argv) > 3 else 16
CLAT = np.arange(-58.75, 59, 2.5); CLON = np.arange(1.25, 360, 2.5)   # FINE grid: 48 x 144 cells of 2.5 deg (~30 Mm)
SUB = np.arange(-1.0, 1.01, 0.5)                                       # 5 x 5 sub-samples per cell (0.5 deg)
def tstamp(f):
    m = re.search(r"AIA(\d{8})_(\d{4})_", os.path.basename(f)); return dt.datetime.strptime(m.group(1) + m.group(2), "%Y%m%d%H%M")
def one(f):
    try:
        h = fits.open(f); hd = h[1].header
        if hd.get("QUALITY", 0) != 0: return None
        raw = h[1].data.astype(float)
        cx, cy = hd["CRPIX1"] - 1, hd["CRPIX2"] - 1
        R = hd["RSUN_OBS"] / hd["CDELT1"]; B0 = hd["CRLT_OBS"] * DEG; L0 = hd["CRLN_OBS"]
        yy, xx = np.indices(raw.shape); r = np.hypot(xx - cx, yy - cy) / R
        disc = float(np.nansum(np.where(r < 1, raw, 0.0)) / max(hd.get("EXPTIME", 1.0), 1e-3))
        im = np.where(raw > 0, raw, np.nan); bins = np.clip((r * 60).astype(int), 0, 59)
        sb, si = bins[::4, ::4].ravel(), im[::4, ::4].ravel()                      # profile from every 4th pixel
        order = np.argsort(sb, kind="stable"); sb, si = sb[order], si[order]
        prof = np.array([np.nanmedian(x) if x.size and np.isfinite(x).any() else np.nan
                         for x in np.split(si, np.searchsorted(sb, np.arange(1, 60)))])
        lim = np.nan_to_num(np.log(im / prof[bins]), nan=0.0)
        lat = (CLAT[:, None, None, None] + SUB[None, None, :, None]) * DEG           # (12,1,10,1)
        lon = (CLON[None, :, None, None] + SUB[None, None, None, :]) * DEG           # (1,36,1,10)
        dl = lon - L0 * DEG
        lat, dl = np.broadcast_arrays(lat, dl)
        X = np.cos(lat) * np.sin(dl); Y = np.sin(lat) * math.cos(B0) - np.cos(lat) * np.cos(dl) * math.sin(B0)
        Z = np.sin(lat) * math.sin(B0) + np.cos(lat) * np.cos(dl) * math.cos(B0)
        v = map_coordinates(lim, [cy + Y * R, cx + X * R], order=1)
        v = np.where(Z > 0.3, v, np.nan)
        cell = np.nanmean(v.reshape(48, 144, -1), -1) if np.any(Z > 0.3) else np.full((48, 144), np.nan)
        good = (Z > 0.3).reshape(48, 144, -1).mean(-1) > 0.9                          # cell fully on the disc
        cell = np.where(good, cell, np.nan)
        muc = Z.reshape(48, 144, -1).mean(-1); muc = np.where(good, muc, np.nan)
        tobs = dt.datetime.strptime(hd["DATE-OBS"][:19], "%Y-%m-%dT%H:%M:%S") + dt.timedelta(seconds=float("0" + hd["DATE-OBS"][19:]) if len(hd["DATE-OBS"]) > 19 else 0)
        return tstamp(f), float(L0), float(hd["CRLT_OBS"]), disc, cell.astype(np.float32), muc.astype(np.float32), tobs
    except Exception:
        return None
if __name__ == "__main__":
    import warnings; warnings.filterwarnings("ignore")
    files = sorted(glob.glob(os.path.join(IND, "AIA*.fits")))
    with Pool(NP) as p: res = [r for r in p.map(one, files, chunksize=20) if r is not None]
    res.sort(key=lambda r: r[0]); t0 = res[0][0].replace(hour=0, minute=0)
    np.savez_compressed(OUT, t=np.array([(r[0] - t0).total_seconds() / 86400 for r in res]),
                        t0=str(t0), crln=np.array([r[1] for r in res]), crlt=np.array([r[2] for r in res]),
                        disc=np.array([r[3] for r in res]), cell=np.stack([r[4] for r in res]),
                        mu=np.stack([r[5] for r in res]), clat=CLAT, clon=CLON,
                        tobs=np.array([(r[6] - t0).total_seconds() / 86400 for r in res]))   # exact DATE-OBS, days since t0
    print(f"{len(res)} good frames of {len(files)} -> {OUT}")
