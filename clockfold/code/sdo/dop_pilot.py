#!/usr/bin/env python3
"""HMI Dopplergram pilot, 2014 only (2026-09-27): hourly full-resolution hmi.V_45s frames through VSO (served by JSOC's
VSO provider; no JSOC export registration), reduced on arrival and deleted.
Per day: one VSO search with one record per hour; fetch at 4 connections; reduce each frame; save
DOPDIR/red/YYYYMMDD.npz; delete the FITS. Days already reduced are skipped, so the run resumes.
Reduction per frame (geometry as reduce_hmi.py): 4096^2 -> 1024^2 by 4x4 nan-mean; CROTA2 applied (HMI is ~180 deg);
frames with QUALITY != 0 or a roll manoeuvre dropped. Stored, velocities in m/s with SDO's radial velocity OBS_VR removed:
  cellV  12 x 36 Carrington cells (10 deg, lat -60..60), mean line-of-sight velocity, mu > 0.3, cell > 90% on disc
  mu     cell-centre mu;  disc  mean velocity over r < 0.95;  crln, crlt, obsvr, obsvw, obsvn;  t (T_REC), tobs (T_OBS)
Solar rotation (+-2 km/s limb to limb) and SDO's transverse velocity make each cell's velocity a function of its viewing
position; the fold's geometry regressors (mu and central-meridian distance) absorb that, as for brightness.
Usage: dop_pilot.py DOPDIR [FIRST_DAY yyyy-mm-dd] [LAST_DAY]"""
import os, sys, math, time, glob, datetime as dt, warnings
import numpy as np
warnings.filterwarnings("ignore")
from astropy.io import fits
from scipy.ndimage import map_coordinates
from multiprocessing import Pool
DEG = math.pi / 180
CLAT = np.arange(-55, 56, 10); CLON = np.arange(5, 360, 10); SUB = np.arange(-4.5, 5, 1.0)
def ttai(s):
    s = s.replace("_TAI", ""); d, tm = s.split("_")
    return dt.datetime.strptime(d, "%Y.%m.%d") + dt.timedelta(seconds=sum(float(x) * m for x, m in zip(tm.split(":"), (3600, 60, 1))))
def reduce_one(f):
    try:
        with fits.open(f) as h:
            x = h[-1]; hd = x.header
            if hd.get("QUALITY", 0) != 0: return None
            rho = float(hd.get("CROTA2", 0.0)) % 360
            if min(abs(rho), abs(rho - 180), abs(rho - 360)) > 1.0: return None
            D = x.data.astype(np.float32)
        n = D.shape[0] // 4
        B = np.nanmean(D[:n * 4, :n * 4].reshape(n, 4, n, 4), axis=(1, 3))          # 1024^2
        cx, cy = (hd["CRPIX1"] - 0.5) / 4 - 0.5, (hd["CRPIX2"] - 0.5) / 4 - 0.5          # 0-based, rebinned
        R = hd["RSUN_OBS"] / (hd["CDELT1"] * 4); B0 = hd["CRLT_OBS"] * DEG; L0 = hd["CRLN_OBS"]; vr = hd.get("OBS_VR", 0.0)
        V = B - vr
        yy, xx = np.indices(V.shape); r = np.hypot(xx - cx, yy - cy) / R
        ind = (r < 0.95) & np.isfinite(V)
        if ind.sum() < 0.5 * math.pi * (0.95 * R) ** 2: return None
        disc = float(np.mean(V[ind]))
        lat = (CLAT[:, None, None, None] + SUB[None, None, :, None]) * DEG
        lon = (CLON[None, :, None, None] + SUB[None, None, None, :]) * DEG
        dl = lon - L0 * DEG; lat, dl = np.broadcast_arrays(lat, dl)
        X = np.cos(lat) * np.sin(dl); Y = np.sin(lat) * math.cos(B0) - np.cos(lat) * np.cos(dl) * math.sin(B0)
        Z = np.sin(lat) * math.sin(B0) + np.cos(lat) * np.cos(dl) * math.cos(B0)
        c, s = math.cos(rho * DEG), math.sin(rho * DEG)
        px, py = cx + R * (X * c + Y * s), cy + R * (-X * s + Y * c)
        Vz = np.nan_to_num(V, nan=0.0); vis = Z > 0.3
        v = np.where(vis, map_coordinates(Vz, [py, px], order=1), np.nan)
        good = vis.reshape(12, 36, -1).mean(-1) > 0.9
        cell = np.where(good, np.nanmean(v.reshape(12, 36, -1), -1), np.nan)
        mu = np.where(good, Z.reshape(12, 36, -1).mean(-1), np.nan)
        return (hd["T_REC"], hd.get("T_OBS", hd["T_REC"]), float(L0), float(hd["CRLT_OBS"]), float(vr),
                float(hd.get("OBS_VW", np.nan)), float(hd.get("OBS_VN", np.nan)), disc, cell.astype(np.float32), mu.astype(np.float32))
    except Exception as e:
        print("  reduce failed", os.path.basename(f), repr(e)[:80], flush=True); return None
def main():
    from sunpy.net import Fido, attrs as a
    import astropy.units as u
    DD = sys.argv[1]; d0 = dt.date.fromisoformat(sys.argv[2]) if len(sys.argv) > 2 else dt.date(2014, 1, 1)
    d1 = dt.date.fromisoformat(sys.argv[3]) if len(sys.argv) > 3 else dt.date(2014, 12, 31)
    os.makedirs(os.path.join(DD, "red"), exist_ok=True); raw = os.path.join(DD, "raw"); os.makedirs(raw, exist_ok=True)
    day = d0; t0 = time.time(); ndone = 0; nfr = 0
    while day <= d1:
        out = os.path.join(DD, "red", f"{day:%Y%m%d}.npz")
        if os.path.exists(out): day += dt.timedelta(days=1); continue
        tries = 0
        while True:
            try:
                res = Fido.search(a.Time(f"{day} 00:00", f"{day} 23:59:59"), a.Instrument.hmi, a.Physobs.los_velocity, a.Sample(3600 * u.s))
                tab = res[0]; break
            except Exception as e:
                tries += 1; print(f"  {day} search failed ({repr(e)[:60]}), retry {tries}", flush=True); time.sleep(60 * tries)
                if tries >= 5: tab = None; break
        if tab is None or len(tab) == 0:
            np.savez(out, empty=True); print(f"{day}: no records", flush=True); day += dt.timedelta(days=1); continue
        dl_dir = os.path.join(raw, f"{day:%Y%m%d}"); os.makedirs(dl_dir, exist_ok=True)
        files = Fido.fetch(tab, path=dl_dir, progress=False, max_conn=2)                # 2 connections (NSO mirror throttles 4)
        for attempt in range(3):
            if not files.errors: break
            time.sleep(60 * (attempt + 1)); files = Fido.fetch(files, path=dl_dir, progress=False, max_conn=2)
        fl = sorted(glob.glob(os.path.join(dl_dir, "*.fits")))
        if len(tab) > 0 and len(fl) < 0.5 * len(tab):
            # never mark a day done when the mirror delivered (almost) nothing: wait and retry the same day
            fails = getattr(main, "fails", 0) + 1; main.fails = fails
            print(f"{day}: only {len(fl)} of {len(tab)} fetched; mirror failing, waiting {10*min(fails,6)} min and retrying", flush=True)
            time.sleep(600 * min(fails, 6)); continue
        main.fails = 0
        with Pool(8) as p: rr = [r for r in p.map(reduce_one, fl) if r is not None]
        if rr:
            np.savez(out, t_rec=np.array([r[0] for r in rr]), t_obs=np.array([r[1] for r in rr]), crln=np.array([r[2] for r in rr]),
                     crlt=np.array([r[3] for r in rr]), obsvr=np.array([r[4] for r in rr]), obsvw=np.array([r[5] for r in rr]),
                     obsvn=np.array([r[6] for r in rr]), disc=np.array([r[7] for r in rr]), cellV=np.stack([r[8] for r in rr]),
                     mu=np.stack([r[9] for r in rr]), clat=CLAT, clon=CLON)
        else:
            np.savez(out, empty=True)
        for f in fl: os.remove(f)
        os.rmdir(dl_dir) if not os.listdir(dl_dir) else None
        ndone += 1; nfr += len(rr); el = time.time() - t0; left = (d1 - day).days
        print(f"{day}: {len(tab)} listed, {len(fl)} fetched, {len(rr)} reduced; {el/ndone/60:.1f} min/day, ETA {left*el/ndone/3600:.1f} h", flush=True)
        day += dt.timedelta(days=1)
    print(f"DONE: {ndone} days, {nfr} frames", flush=True)
if __name__ == "__main__":
    main()
