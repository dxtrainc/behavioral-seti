#!/usr/bin/env python3
"""CLOCK-FREE reduction of the new-channel archives (Tests 20-23), no folding. Times as days since 2010-01-01 UTC.
 goes XRS 1-s (G16, G18): 10-s means of xrsa_flux, xrsb_flux where flags == 0 (>= 5 good samples)  -> xrs_gNN.npz
 goes16 EUVS 1-min: 8 line/index channels where their flag == 0                                   -> euvs_g16.npz
 Wind/WAVES H1 1-min: log10 of E_VOLTAGE (RAD1 256, RAD2 256, TNR 96 channels), fill -> NaN        -> waves_YYYY.npz
Usage: reduce_newch.py xrs16|xrs18|euvs|waves [NPROC]"""
import os, sys, glob, datetime as dt, numpy as np
from multiprocessing import Pool
W = sys.argv[1]; NP = int(sys.argv[2]) if len(sys.argv) > 2 else 16
B = os.path.expanduser("~/newch"); E2010 = dt.datetime(2010, 1, 1)
def nc_days(ncvar_time):
    import netCDF4
    return (netCDF4.num2date(ncvar_time[:], ncvar_time.units, only_use_cftime_datetimes=False, only_use_python_datetimes=True))
def xrs_one(f):
    import netCDF4
    try:
        d = netCDF4.Dataset(f); tt = d.variables["time"]; t0 = netCDF4.num2date(tt[0], tt.units, only_use_cftime_datetimes=False, only_use_python_datetimes=True)
        sec = np.asarray(tt[:], float) - float(tt[0]); base = (t0 - E2010).total_seconds() / 86400
        out = []
        for ch in ("xrsa", "xrsb"):
            v = np.asarray(d.variables[f"{ch}_flux"][:].filled(np.nan), float); fl = np.asarray(d.variables[f"{ch}_flags"][:].filled(1))
            v[(fl != 0) | ~np.isfinite(v) | (v <= 0)] = np.nan; b = np.floor(sec / 10).astype(int); ok = np.isfinite(v)
            n = np.bincount(b[ok], minlength=b.max() + 1); s = np.bincount(b[ok], weights=v[ok], minlength=b.max() + 1)
            m = np.where(n >= 5, s / np.maximum(n, 1), np.nan); out.append(m)
        L = min(len(out[0]), len(out[1])); t = base + (np.arange(L) * 10 + 5) / 86400
        return t, out[0][:L].astype(np.float32), out[1][:L].astype(np.float32)
    except Exception as e:
        print("  fail", os.path.basename(f), repr(e)[:60], flush=True); return None
EUV = ("irr_256", "irr_284", "irr_304", "irr_1175", "irr_1216", "irr_1335", "irr_1405", "MgII_EXIS")
def euvs_one(f):
    import netCDF4
    try:
        d = netCDF4.Dataset(f); tt = d.variables["time"]; ts = netCDF4.num2date(tt[:], tt.units, only_use_cftime_datetimes=False, only_use_python_datetimes=True)
        t = np.array([(x - E2010).total_seconds() / 86400 for x in ts]); cols = []
        for v in EUV:
            a = np.asarray(d.variables[v][:].filled(np.nan), float); fk = v + "_flag" if v != "MgII_EXIS" else "MgII_flag"
            if fk in d.variables: a[np.asarray(d.variables[fk][:].filled(1)) != 0] = np.nan
            cols.append(a.astype(np.float32))
        return t, np.stack(cols, 1)
    except Exception as e:
        print("  fail", os.path.basename(f), repr(e)[:60], flush=True); return None
def waves_one(f):
    import cdflib
    try:
        c = cdflib.CDF(f); ep = cdflib.cdfepoch.to_datetime(c.varget("Epoch"))
        t = (np.array(ep, dtype="datetime64[ms]") - np.datetime64("2010-01-01")).astype(float) / 86400e3
        parts = []
        for v in ("E_VOLTAGE_RAD1", "E_VOLTAGE_RAD2", "E_VOLTAGE_TNR"):
            a = np.asarray(c.varget(v), float); a[(a <= 0) | (a > 1e30) | ~np.isfinite(a)] = np.nan; parts.append(np.log10(a).astype(np.float32))
        return t, np.concatenate(parts, 1)
    except Exception as e:
        print("  fail", os.path.basename(f), repr(e)[:60], flush=True); return None
if W in ("xrs16", "xrs18"):
    fs = sorted(glob.glob(f"{B}/goes{W[3:]}_xrs1s/*.nc"))
    with Pool(NP) as p: R = [r for r in p.map(xrs_one, fs, chunksize=8) if r is not None]
    t = np.concatenate([r[0] for r in R]); a = np.concatenate([r[1] for r in R]); b = np.concatenate([r[2] for r in R]); o = np.argsort(t)
    np.savez(f"{B}/xrs_g{W[3:]}.npz", t=t[o], xrsa=a[o], xrsb=b[o]); print(f"{W}: {len(R)} days, {len(t)} 10-s bins, good a {np.isfinite(a).mean():.3f} b {np.isfinite(b).mean():.3f}")
elif W in ("euvs", "euvs18"):
    G = "18" if W == "euvs18" else "16"; fs = sorted(glob.glob(f"{B}/goes{G}_euvs1m/*.nc"))
    with Pool(NP) as p: R = [r for r in p.map(euvs_one, fs, chunksize=8) if r is not None]
    t = np.concatenate([r[0] for r in R]); X = np.concatenate([r[1] for r in R]); o = np.argsort(t)
    np.savez(f"{B}/euvs_g{G}.npz", t=t[o], X=X[o], names=np.array(EUV)); print(f"euvs: {len(R)} days, {len(t)} minutes; good fraction per channel {np.isfinite(X).mean(0).round(3)}")
elif W == "waves":
    fs = sorted(glob.glob(f"{B}/wind_waves/*.cdf")); years = sorted({os.path.basename(f)[10:14] for f in fs})
    for y in years:
        fy = [f for f in fs if os.path.basename(f)[10:14] == y]
        with Pool(NP) as p: R = [r for r in p.map(waves_one, fy, chunksize=4) if r is not None]
        if not R: continue
        t = np.concatenate([r[0] for r in R]); X = np.concatenate([r[1] for r in R]); o = np.argsort(t)
        np.savez(f"{B}/waves_{y}.npz", t=t[o], X=X[o]); print(f"waves {y}: {len(R)} days, {len(t)} minutes, finite {np.isfinite(X).mean():.3f}", flush=True)
print("DONE", W)
