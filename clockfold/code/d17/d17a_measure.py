#!/usr/bin/env python3
"""D17 Part A COST MEASUREMENT (D17_PREREG COMPUTE: measured on a dry subset before G1). No D17 statistic is computed.
One month (2014-06) of each Part A series, hourly, exported by JSOC with server-side rebin to 2048^2:
  hmi.Ic_720s (continuum), hmi.M_720s (line-of-sight field), aia.lev1_uv_24 1700 A.
Measures: JSOC staging time, files, MB, download time (4 parallel fetches); per-frame reduction time (limb-darkening
normalisation for Ic / 1700, |B| for M; orthographic reprojection of the visible mu > 0.6 disc onto the 0.05-deg Carrington grid,
|lat| <= 60); the mapped patch size; and the cost of adding one patch into N rate-shifted accumulators (numpy, one core).
Output: printed table + runs/a_measure.json. Downloaded FITS are deleted at the end."""
import os, sys, time, json, glob, math, numpy as np
from astropy.io import fits
from scipy.ndimage import map_coordinates
sys.path.insert(0, os.path.expanduser("~/sdo")); import dop_jsoc as DJ, drms
os.chdir(os.path.expanduser("~/d17")); OUTD = "runs/a_measure"; os.makedirs(OUTD, exist_ok=True)
SERIES = {"Ic": "hmi.Ic_720s[2014.06.01_00:00:00_TAI/30d@1h]", "M": "hmi.M_720s[2014.06.01_00:00:00_TAI/30d@1h]",
          "AIA1700": "aia.lev1_uv_24[2014-06-01T00:00:00Z/30d@1h][1700]"}
DEG = math.pi / 180; RES = 0.05; LAT = np.arange(-60 + RES / 2, 60, RES)
c = drms.Client(email=DJ.EMAIL); M_ = {}
for name, ds in SERIES.items():
    d = os.path.join(OUTD, name); os.makedirs(d, exist_ok=True); m = {"ds": ds}
    try:
        t0 = time.time()
        with open(DJ.LOCK, "w") as lk:
            import fcntl; fcntl.flock(lk, fcntl.LOCK_EX)
            r = c.export(ds, method="url", protocol="fits", process={"rebin": {"method": "boxcar", "scale": 0.5}}); r.wait(sleep=20, timeout=7200)
        m["staging_s"] = time.time() - t0; m["status"] = int(r.status); t1 = time.time(); n = DJ.pdownload(r, d); m["download_s"] = time.time() - t1
        fl = sorted(glob.glob(os.path.join(d, "*.fits"))); m["files"] = len(fl); m["listed"] = len(r.urls); m["MB"] = sum(os.path.getsize(f) for f in fl) / 1e6
    except Exception as e:
        m["error"] = repr(e)[:300]; fl = []
    M_[name] = m; print(name, {k: (round(v, 1) if isinstance(v, float) else v) for k, v in m.items() if k != "ds"}, flush=True)
def reproject(f, kind):
    with fits.open(f) as h:
        x = h[-1]; hd = x.header; D = x.data.astype(np.float32)
    cx, cy = hd["CRPIX1"] - 1.0, hd["CRPIX2"] - 1.0; R = hd["RSUN_OBS"] / hd["CDELT1"]; B0 = hd["CRLT_OBS"] * DEG; L0 = hd["CRLN_OBS"]
    rho = float(hd.get("CROTA2", 0.0)) * DEG
    if kind == "Ic" or kind == "AIA1700":
        yy, xx = np.indices(D.shape); rr = np.hypot(xx - cx, yy - cy) / R; ok = (rr < 1) & np.isfinite(D)
        bins = np.minimum((rr[ok] * 60).astype(int), 59); prof = np.array([np.median(D[ok][bins == b]) if np.any(bins == b) else np.nan for b in range(60)])
        D = D / np.interp(rr, (np.arange(60) + 0.5) / 60, prof)
    else:
        D = np.abs(D)
    lonr = np.arange(-53, 53, RES) * DEG                           # mu > 0.6 lies within ~53 deg of disc centre
    la, dl = np.meshgrid(LAT * DEG, lonr, indexing="ij")
    X = np.cos(la) * np.sin(dl); Y = np.sin(la) * math.cos(B0) - np.cos(la) * np.cos(dl) * math.sin(B0)
    Z = np.sin(la) * math.sin(B0) + np.cos(la) * np.cos(dl) * math.cos(B0)
    cr, sr = math.cos(rho), math.sin(rho); px, py = cx + R * (X * cr + Y * sr), cy + R * (-X * sr + Y * cr)
    V = map_coordinates(np.nan_to_num(D), [py, px], order=1); V[Z < 0.6] = np.nan
    return V.astype(np.float32), L0
RT = {}
for name in SERIES:
    fl = sorted(glob.glob(os.path.join(OUTD, name, "*.fits")))[:20]
    if not fl: continue
    ts = []
    for f in fl:
        t = time.time(); V, L0 = reproject(f, name); ts.append(time.time() - t)
    RT[name] = {"s_per_frame": float(np.median(ts)), "patch_px": int(V.size), "patch_valid_px": int(np.isfinite(V).sum()), "patch_MB_f16": V.size * 2 / 1e6}
    print(name, "reduction", {k: round(v, 2) if isinstance(v, float) else v for k, v in RT[name].items()}, flush=True)
# stacking cost: add one patch into N full Carrington accumulators at shifted longitudes (numpy, one core)
NLON = int(360 / RES); acc_n = 50; ACC = np.zeros((acc_n, len(LAT), NLON), np.float32); V = np.nan_to_num(V)
shifts = np.random.default_rng(1).integers(0, NLON, acc_n); t = time.time()
for k in range(acc_n):
    s0 = shifts[k]; w = V.shape[1]; idx = (s0 + np.arange(w)) % NLON; ACC[k][:, idx] += V
st = (time.time() - t) / acc_n
print(f"stacking: {st*1e3:.1f} ms per (frame, rate) on one core; accumulator {ACC[0].nbytes/1e6:.0f} MB each", flush=True)
json.dump({"downloads": M_, "reduction": RT, "stack_s_per_frame_rate": st, "acc_MB": ACC[0].nbytes / 1e6}, open("runs/a_measure.json", "w"), indent=1)
for f in glob.glob(os.path.join(OUTD, "*", "*.fits")): os.remove(f)
print("done; FITS deleted")
