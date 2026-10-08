#!/usr/bin/env python3
"""Reduce RSTN 1-second solar radio flux (NOAA NCEI rstn-1-second) to per-site, per-year arrays for the clock searches
(2026-09-26). Frequencies (MHz): 245, 410, 610, 1415, 2695, 4995, 8800, 15400. Values are total flux in SFU.

Two file formats, told apart by the header:
  OLD (to ~1999): 23-line header ending '#', then 'STN MM/DD/YYYY HH:MM:SS |  v1 f1  v2 f2 ...' with 9 value/flag pairs
       (the 9th channel is unused). Flag '..' normal, 'C.' calibration -> dropped, '.B' burst -> flagged.
  NEW: 'STNYYYYMMDDHHMMSS' then 8 right-aligned integer fields. FIXED WIDTH, not whitespace-delimited: fields may be
       blank, and splitting on whitespace would shift later values into the wrong frequency. The field width differs
       between files (lines of 66, 74 or 82 characters = 6, 7 or 8 per field), so it is set per file from the modal
       line length; shorter lines are padded with blanks, longer ones dropped.
Station codes are 4 alphanumerics (Sagamore Hill is K7OL, with a digit).
Lines more than 1.5 d from the file's median time are dropped (corrupt timestamps). The excursion threshold's sigma is
floored at one quantization step (1 SFU relative to the median flux).
Per second and frequency a value is invalid when missing, <= 0, below 30% of that file's median for the frequency
(stowed, off-Sun, blocked), or in a calibration. Stored:
  logF  log flux (fractional depths), nan = invalid
  flag  excursion mask: |logF - 10-min running median of 1-min medians| > 6 sigma_dev, sigma_dev = MAD of that
        deviation for the file and frequency; symmetric (bursts up, interference and dropouts down alike), padded
        +-60 s; old-format burst flags are added. Kept as a mask, not deleted.
  t     days since 2010-01-01 00:00 UT (the SDO/NoRP axis). Duplicate seconds (files overlap at midnight) keep the first.
Usage: reduce_rstn.py RSTN_DIR SITE YEAR OUT.npz [NPROC]"""
import glob, gzip, os, re, sys, datetime as dt
import numpy as np
from multiprocessing import Pool
NF = 8
T2010 = dt.datetime(2010, 1, 1)
NEW = re.compile(rb"^[A-Z0-9]{4}\d{14}")
def days(y, mo, d, h, mi, s):
    """Vectorized UT -> days since 2010-01-01 (proleptic Gregorian via days-from-civil)."""
    y = y - (mo <= 2); era = y // 400; yoe = y - era * 400
    doy = (153 * (mo + np.where(mo > 2, -3, 9)) + 2) // 5 + d - 1
    doe = yoe * 365 + yoe // 4 - yoe // 100 + doy
    dn = era * 146097 + doe - 719468 - 14610                     # 14610 = days from 1970-01-01 to 2010-01-01
    return dn + (h * 3600 + mi * 60 + s) / 86400.0
def parse_new(lines):
    body = [l.rstrip(b"\r") for l in lines if NEW.match(l)]
    if len(body) < 600: return None
    lens = np.array([len(l) for l in body]); W = int(np.bincount(lens).argmax()); w = (W - 18) // NF
    if w < 5 or 18 + NF * w != W: return None
    body = [l.ljust(W) for l in body if len(l) <= W]
    m = np.frombuffer(b"".join(body), np.uint8).reshape(-1, W)
    dg = m[:, 4:18].astype(np.int64) - 48
    num = lambda a, b: (dg[:, a:b] * 10 ** np.arange(b - a - 1, -1, -1)).sum(1)
    t = days(num(0, 4), num(4, 6), num(6, 8), num(8, 10), num(10, 12), num(12, 14))
    v = np.full((len(m), NF), np.nan)
    wt = 10.0 ** np.arange(w - 1, -1, -1)
    for q in range(NF):
        f = m[:, 18 + q * w: 18 + (q + 1) * w]
        isd = (f >= 48) & (f <= 57); neg = (f == 45).any(1)
        good = isd.any(1) & ((isd | (f == 32) | (f == 45)).all(1))
        val = ((f.astype(float) - 48) * isd * wt).sum(1)
        v[:, q] = np.where(good, np.where(neg, -val, val), np.nan)
    return t, v, np.zeros_like(v, bool)
def parse_old(lines):
    t, V, B = [], [], []
    for l in lines:
        if b"|" not in l or len(l) < 30 or l[4:5] != b" " or l[7:8] != b"/": continue
        try:
            a, b = l.split(b"|", 1); tok = b.split()
            if len(tok) < 2 * NF: continue
            mo, d, y = int(a[5:7]), int(a[8:10]), int(a[11:15]); h, mi, s = int(a[16:18]), int(a[19:21]), int(a[22:24])
            vals = [float(tok[2 * q]) for q in range(NF)]; fl = tok[1:2 * NF:2]
        except ValueError:
            continue
        t.append((y, mo, d, h, mi, s)); V.append([np.nan if x.startswith(b"C") else v for v, x in zip(vals, fl)])
        B.append([x.endswith(b"B") for x in fl])
    if len(t) < 600: return None
    a = np.array(t, np.int64)
    return days(*a.T), np.array(V, float), np.array(B, bool)
def runmed(x, w):
    h = w // 2; xp = np.pad(x, h, constant_values=np.nan)
    return np.nanmedian(np.lib.stride_tricks.sliding_window_view(xp, w), axis=1)
def one(f):
    try:
        with gzip.open(f, "rb") as h: lines = h.read().splitlines()
        head = b"".join(lines[:6])
        r = parse_old(lines) if (b"Tape Records" in head or b"|" in head) else parse_new(lines)
        if r is None: return None
        t, v, bflag = r
        tm = np.median(t); near = np.abs(t - tm) < 1.5                          # corrupt timestamps (years off) would
        t, v, bflag = t[near], v[near], bflag[near]                            # otherwise make the 1-s grid span years
        if len(t) < 600 or t.max() - t.min() > 3: return None
        o = np.argsort(t, kind="stable"); t, v, bflag = t[o], v[o], bflag[o]
        u = np.concatenate([[True], np.diff(t) > 1e-7]); t, v, bflag = t[u], v[u], bflag[u]
        logF = np.full(v.shape, np.nan, np.float32); flag = np.zeros(v.shape, bool)
        sec = np.round((t - t[0]) * 86400).astype(np.int64); ns = int(sec[-1]) + 1
        for q in range(NF):
            x = v[:, q]; ok = np.isfinite(x) & (x > 0)
            if ok.sum() < 600: continue
            ok &= x > 0.3 * np.median(x[ok])
            lx = np.where(ok, np.log(np.where(ok, x, 1.0)), np.nan); logF[:, q] = lx
            g = np.full(ns, np.nan); g[sec] = lx                                   # regular 1-s grid for the median
            nm = ns // 60 + 1; gm = np.full(nm * 60, np.nan); gm[:ns] = g
            with np.errstate(all="ignore"):
                m1 = np.nanmedian(gm.reshape(nm, 60), axis=1)
            base = np.repeat(runmed(m1, 11), 60)[:ns][sec]
            dev = lx - base; dv = dev[np.isfinite(dev)]
            if dv.size < 100: continue
            # floor at one quantization step: early files are quantized (~1 SFU), and a MAD near zero would flag
            # ordinary 1-SFU steps as 6-sigma excursions (17-38% of Learmonth 1995 before this floor)
            sig = max(1.4826 * np.median(np.abs(dv - np.median(dv))), 1.0 / np.nanmedian(np.exp(lx)))
            bad = np.zeros(ns, bool)
            if sig > 0: bad[sec] = (np.abs(dev) > 6 * sig) | (~np.isfinite(base) & np.isfinite(lx))
            bad[sec] |= bflag[:, q]
            if bad.any(): flag[:, q] = (np.convolve(bad.astype(float), np.ones(121), mode="same") > 0)[sec]
        keep = np.isfinite(logF).any(1)
        return t[keep], logF[keep], flag[keep]
    except Exception as e:
        print("skip", os.path.basename(f), repr(e)[:100], flush=True)
        return None
if __name__ == "__main__":
    import warnings; warnings.filterwarnings("ignore")
    RD, SITE, Y, OUT = sys.argv[1:5]; NP = int(sys.argv[5]) if len(sys.argv) > 5 else 16
    files = sorted(glob.glob(os.path.join(RD, SITE, Y, "*.gz")))
    with Pool(NP) as p: res = [r for r in p.map(one, files, chunksize=4) if r is not None]
    if not res: print(f"{SITE} {Y}: no usable files of {len(files)}"); sys.exit(0)
    t = np.concatenate([r[0] for r in res]); o = np.argsort(t, kind="stable")
    L = np.concatenate([r[1] for r in res])[o]; F = np.concatenate([r[2] for r in res])[o]; t = t[o]
    u = np.concatenate([[True], np.diff(t) > 1e-7]); t, L, F = t[u], L[u], F[u]
    np.savez(OUT, t=t, logF=L, flag=F, freqs_mhz=np.array([245, 410, 610, 1415, 2695, 4995, 8800, 15400]), site=SITE, t0="2010-01-01 00:00:00")
    cov = np.isfinite(L).mean(0); fl = [(F[:, q] & np.isfinite(L[:, q])).sum() / max(np.isfinite(L[:, q]).sum(), 1) for q in range(NF)]
    print(f"{SITE} {Y}: {len(res)} files of {len(files)}, {len(t)} s ({len(t)/86400:.1f} d); coverage {' '.join(f'{c:.0%}' for c in cov)}; "
          f"flagged {' '.join(f'{x:.0%}' for x in fl)} -> {OUT}", flush=True)
