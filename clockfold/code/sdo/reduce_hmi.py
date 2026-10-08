#!/usr/bin/env python3
"""Reduce hourly HMI line-of-sight magnetograms (hmi.M_720s, 1024^2, Gauss) to the same arrays reduce_frames.py makes
for AIA, so the clock-folding scripts run unchanged:
  t, tobs  days since the first frame's midnight (T_REC, T_OBS; TAI)
  crln     Carrington longitude of disc centre (CRLN_OBS); crlt = B0 (CRLT_OBS)
  disc     mean |B_los| over the disc (r < 0.95), Gauss        discS  mean signed B_los (Sun-as-a-star mean field)
  cell     12 x 36 Carrington grid (10 deg; lat -60..60) of log(mean |B_los| / G), mu > 0.3 -- log, so injected
           depths are fractional as for AIA        cellS  signed mean B_los, Gauss
  mu       mu at each cell centre (nan when not visible)
Unlike AIA level 1.5, HMI images are NOT de-rotated: CROTA2 is applied, and frames taken during a roll manoeuvre
(CROTA2 more than 1 deg from 0 or 180) are dropped. Magnetograms are a field, not a brightness: no limb-darkening
profile is divided out.
Usage: reduce_hmi.py INDIR OUT.npz [NPROC]"""
import glob, os, sys, math, datetime as dt
import numpy as np
from astropy.io import fits
from scipy.ndimage import map_coordinates
from multiprocessing import Pool
DEG = math.pi / 180
IND, OUT = sys.argv[1], sys.argv[2]; NP = int(sys.argv[3]) if len(sys.argv) > 3 else 16
CLAT = np.arange(-55, 56, 10); CLON = np.arange(5, 360, 10)
SUB = np.arange(-4.5, 5, 1.0)
def ttai(s):                                               # '2014.01.01_00:00:00_TAI' or with fractional seconds
    s = s.replace("_TAI", ""); d, tm = s.split("_")
    return dt.datetime.strptime(d, "%Y.%m.%d") + dt.timedelta(seconds=sum(float(x) * m for x, m in zip(tm.split(":"), (3600, 60, 1))))
def one(f):
    try:
        h = fits.open(f); hd = h[1].header
        if hd.get("QUALITY", 0) != 0: return None
        rho = float(hd.get("CROTA2", 0.0))
        if min(abs(rho) % 360, abs(abs(rho) % 360 - 180), abs(abs(rho) % 360 - 360)) > 1.0: return None
        B = h[1].data.astype(float)
        cx, cy = hd["CRPIX1"] - 1, hd["CRPIX2"] - 1
        R = hd["RSUN_OBS"] / hd["CDELT1"]; B0 = hd["CRLT_OBS"] * DEG; L0 = hd["CRLN_OBS"]
        yy, xx = np.indices(B.shape); r = np.hypot(xx - cx, yy - cy) / R
        ind = (r < 0.95) & np.isfinite(B)
        if ind.sum() < 0.5 * math.pi * (0.95 * R) ** 2: return None
        disc, discS = float(np.mean(np.abs(B[ind]))), float(np.mean(B[ind]))
        Bz = np.nan_to_num(B, nan=0.0); Ba = np.abs(Bz)
        lat = (CLAT[:, None, None, None] + SUB[None, None, :, None]) * DEG
        lon = (CLON[None, :, None, None] + SUB[None, None, None, :]) * DEG
        dl = lon - L0 * DEG
        lat, dl = np.broadcast_arrays(lat, dl)
        X = np.cos(lat) * np.sin(dl); Y = np.sin(lat) * math.cos(B0) - np.cos(lat) * np.cos(dl) * math.sin(B0)
        Z = np.sin(lat) * math.sin(B0) + np.cos(lat) * np.cos(dl) * math.cos(B0)
        c, s = math.cos(rho * DEG), math.sin(rho * DEG)
        px, py = cx + R * (X * c + Y * s), cy + R * (-X * s + Y * c)          # solar (X east-west, Y north) -> pixels
        vis = Z > 0.3
        va = np.where(vis, map_coordinates(Ba, [py, px], order=1), np.nan)
        vs = np.where(vis, map_coordinates(Bz, [py, px], order=1), np.nan)
        good = vis.reshape(12, 36, -1).mean(-1) > 0.9
        cell = np.where(good, np.log(np.maximum(np.nanmean(va.reshape(12, 36, -1), -1), 1e-3)), np.nan)
        cellS = np.where(good, np.nanmean(vs.reshape(12, 36, -1), -1), np.nan)
        muc = np.where(good, Z.reshape(12, 36, -1).mean(-1), np.nan)
        return ttai(hd["T_REC"]), float(L0), float(hd["CRLT_OBS"]), disc, discS, cell.astype(np.float32), cellS.astype(np.float32), muc.astype(np.float32), ttai(hd.get("T_OBS", hd["T_REC"]))
    except Exception:
        return None
if __name__ == "__main__":
    import warnings; warnings.filterwarnings("ignore")
    files = sorted(glob.glob(os.path.join(IND, "hmi_M_*.fits")))
    with Pool(NP) as p: res = [r for r in p.map(one, files, chunksize=20) if r is not None]
    res.sort(key=lambda r: r[0]); t0 = res[0][0].replace(hour=0, minute=0, second=0, microsecond=0)
    np.savez_compressed(OUT, t=np.array([(r[0] - t0).total_seconds() / 86400 for r in res]),
                        t0=str(t0), crln=np.array([r[1] for r in res]), crlt=np.array([r[2] for r in res]),
                        disc=np.array([r[3] for r in res]), discS=np.array([r[4] for r in res]),
                        cell=np.stack([r[5] for r in res]), cellS=np.stack([r[6] for r in res]),
                        mu=np.stack([r[7] for r in res]), clat=CLAT, clon=CLON,
                        tobs=np.array([(r[8] - t0).total_seconds() / 86400 for r in res]))
    print(f"{len(res)} good frames of {len(files)} -> {OUT}")
