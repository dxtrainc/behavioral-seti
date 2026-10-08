#!/usr/bin/env python3
"""Reduce Nobeyama Radio Polarimeter (NoRP) daily FITS files to 1-s series for the clock searches (2026-09-26).
Frequencies: 1, 2, 3.75 and 9.4 GHz only. Per the NoRP ReadMe, 17/35/80 GHz are dominated by weather outside flares.
A frequency is dropped for a whole day when that day's manually checked daily flux (PHU DAILYFxx) is missing or -10000.
Per 1-s bin (10 samples at 0.1 s), a sample counts only when DVal = 1, Cal = 0 (on the Sun, not a Sky/Amb/Zero scan),
flux finite and > 0; a bin needs >= 5 such samples. Stored per bin and frequency:
  logI   log of the mean calibrated Stokes-I flux (SFU), so depths are fractional        (nan = no data)
  vfrac  mean Stokes-V / mean Stokes-I (circular polarization fraction)
  flag   True inside an excursion: |logI - 10-min running median of 1-min medians| > 6 sigma_dev, padded +-60 s.
         sigma_dev is the robust (MAD) spread of that deviation itself for the day and frequency, NOT the white 1-s
         noise: the flux wanders on minute scales by 3-9x the white noise (1 GHz worst), and a white-noise threshold
         flagged 32% of solar-minimum 1995 at 1 GHz, as many dips as rises. Symmetric on purpose: catches bursts
         (up) and dropouts (down) alike, and does not bias a fold. Kept as a mask, not deleted.
  t      bin centre, days since 2010-01-01 00:00 UT (same axis as the SDO records); NoRP Time is s since 1979-01-01 UT
Filenames carry the JST start date; the times inside are UT and are used as is.
Usage: reduce_norp.py NORP_DIR YEAR OUT.npz [NPROC]"""
import glob, os, sys, datetime as dt
import numpy as np
from astropy.io import fits
from multiprocessing import Pool
FR = [("1GHz", "DAILYF01"), ("2GHz", "DAILYF02"), ("4GHz", "DAILYF04"), ("9GHz", "DAILYF09")]
OFF = (dt.datetime(2010, 1, 1) - dt.datetime(1979, 1, 1)).total_seconds()
def runmed(x, w):
    """Running median over odd window w, ignoring nan (x is short: 1-min medians)."""
    h = w // 2; xp = np.pad(x, h, constant_values=np.nan)
    return np.nanmedian(np.lib.stride_tricks.sliding_window_view(xp, w), axis=1)
def one(f):
    try:
        with fits.open(f) as h:
            ph, d = h[0].header, h[1].data
            T = np.asarray(d["Time"][0], float)
            sec = np.floor(T).astype(np.int64); s0 = sec.min(); ns = int(sec.max() - s0) + 1
            if ns < 600 or ns > 20 * 3600: return None
            idx = sec - s0
            logI = np.full((ns, 4), np.nan, np.float32); vfr = np.full((ns, 4), np.nan, np.float32)
            flag = np.zeros((ns, 4), bool)
            for q, (fr, key) in enumerate(FR):
                df = ph.get(key)
                if df is None or df <= 0: continue
                I = np.asarray(d["CalI_" + fr][0], float); V = np.asarray(d["CalV_" + fr][0], float)
                g = (np.asarray(d["DVal_" + fr][0]) == 1) & (np.asarray(d["Cal_" + fr][0]) == 0) & np.isfinite(I) & (I > 0) & np.isfinite(V)
                n = np.bincount(idx[g], minlength=ns)
                sI = np.bincount(idx[g], weights=I[g], minlength=ns); sV = np.bincount(idx[g], weights=V[g], minlength=ns)
                ok = n >= 5
                if ok.sum() < 600: continue
                mI = np.where(ok, sI / np.maximum(n, 1), np.nan)
                x = np.log(mI); logI[:, q] = x; vfr[:, q] = np.where(ok, sV / np.maximum(sI, 1e-30), np.nan)
                # excursion flag: deviation from a 10-min running median of 1-min medians
                nm = ns // 60 + 1; xm = np.full(nm * 60, np.nan); xm[:ns] = x
                m1 = np.nanmedian(xm.reshape(nm, 60), axis=1)
                base = np.repeat(runmed(m1, 11), 60)[:ns]
                dev = x - base; dv = dev[np.isfinite(dev)]
                sig = 1.4826 * np.median(np.abs(dv - np.median(dv))) if dv.size > 100 else np.nan
                if not np.isfinite(sig) or sig <= 0: continue
                bad = np.abs(dev) > 6 * sig
                bad |= ~np.isfinite(base) & np.isfinite(x)
                if bad.any():
                    k = np.convolve(bad.astype(float), np.ones(121), mode="same") > 0
                    flag[:, q] = k
            keep = np.isfinite(logI).any(1)
            t = (s0 + np.arange(ns) + 0.5 - OFF) / 86400.0
            return t[keep], logI[keep], vfr[keep], flag[keep]
    except Exception as e:
        print("skip", os.path.basename(f), repr(e)[:80], flush=True)
        return None
if __name__ == "__main__":
    import warnings; warnings.filterwarnings("ignore")
    ND, Y, OUT = sys.argv[1], sys.argv[2], sys.argv[3]; NP = int(sys.argv[4]) if len(sys.argv) > 4 else 16
    files = sorted(glob.glob(os.path.join(ND, Y, "norp*.fits.gz")))
    with Pool(NP) as p: res = [r for r in p.map(one, files, chunksize=4) if r is not None]
    t = np.concatenate([r[0] for r in res]); o = np.argsort(t, kind="stable")
    L = np.concatenate([r[1] for r in res])[o]; Vf = np.concatenate([r[2] for r in res])[o]; B = np.concatenate([r[3] for r in res])[o]
    t = t[o]; u = np.concatenate([[True], np.diff(t) > 0]); t, L, Vf, B = t[u], L[u], Vf[u], B[u]     # drop overlap duplicates
    np.savez(OUT, t=t, logI=L, vfrac=Vf, flag=B, freqs_ghz=np.array([1.0, 2.0, 3.75, 9.4]), t0="2010-01-01 00:00:00")
    cov = np.isfinite(L).mean(0); bf = [(B[:, q] & np.isfinite(L[:, q])).sum() / max(np.isfinite(L[:, q]).sum(), 1) for q in range(4)]
    print(f"{Y}: {len(res)} days of {len(files)}, {len(t)} 1-s bins ({len(t)/86400:.1f} d of data); "
          f"coverage by freq {', '.join(f'{c:.0%}' for c in cov)}; flagged {', '.join(f'{b:.1%}' for b in bf)} -> {OUT}", flush=True)
