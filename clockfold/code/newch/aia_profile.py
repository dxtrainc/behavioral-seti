#!/usr/bin/env python3
"""Test 22 re-reduction (TEST22_LIMB_PREREG.txt Amendment 2): AIA 1700 A synoptic frames (level 1.5, 1024^2), the same
selection as aia_fetch.py (per hour, the frame nearest minutes 0/12/24/36/48; QUALITY == 0), STREAMED: each frame is
downloaded to memory, reduced, and discarded. Stored per frame: the 60-bin radial profile P(r) (median of the pixels
with raw > 0 in r = [i/60, (i+1)/60) solar radii), the pixel count per bin, the disc sum per second (as reduce_frames.py),
exposure time DATE-OBS (days since 2010-01-01), CRLN_OBS, CRLT_OBS. Resumable per day (one .npz per day in OUT/YYYY/).
Usage: aia_profile.py YEAR OUT [THREADS]"""
import os, re, sys, io, time, datetime as dt, urllib.request, numpy as np
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
BASE = "https://jsoc1.stanford.edu/data/aia/synoptic"; WAVE = "1700"
year, OUT = int(sys.argv[1]), sys.argv[2]; NTH = int(sys.argv[3]) if len(sys.argv) > 3 else 6
TARGETS = (0, 12, 24, 36, 48); E2010 = dt.datetime(2010, 1, 1)
def get(url, tries=4):
    for k in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                b = r.read(); n = r.headers.get("Content-Length")
                if n is not None and int(n) != len(b): raise IOError("short read")
                return b
        except urllib.error.HTTPError as e:
            if e.code == 404: return None
        except Exception:
            pass
        time.sleep(5 * (k + 1))
    return None
def reduce_bytes(b):
    h = fits.open(io.BytesIO(b)); hd = h[1].header
    if hd.get("QUALITY", 0) != 0: return None
    raw = h[1].data.astype(float); cx, cy = hd["CRPIX1"] - 1, hd["CRPIX2"] - 1; R = hd["RSUN_OBS"] / hd["CDELT1"]
    yy, xx = np.indices(raw.shape); r = np.hypot(xx - cx, yy - cy) / R
    disc = float(np.nansum(np.where(r < 1, raw, 0.0)) / max(hd.get("EXPTIME", 1.0), 1e-3))
    sel = (r < 1) & (raw > 0) & np.isfinite(raw); bi = (r[sel] * 60).astype(np.int64); v = raw[sel]
    o = np.argsort(bi, kind="stable"); bi, v = bi[o], v[o]; st = np.searchsorted(bi, np.arange(61))
    prof = np.array([np.median(v[st[i]:st[i + 1]]) if st[i + 1] > st[i] else np.nan for i in range(60)], np.float32)
    cnt = np.diff(st).astype(np.int32)
    tobs = (dt.datetime.strptime(hd["DATE-OBS"][:23], "%Y-%m-%dT%H:%M:%S.%f") - E2010).total_seconds() / 86400
    return tobs, float(hd["CRLN_OBS"]), float(hd["CRLT_OBS"]), disc, prof, cnt
def hour(t):
    d = f"{BASE}/{t:%Y/%m/%d}/H{t:%H}00/"; html = get(d); out = []
    if not html: return out
    names = sorted(set(re.findall(rf'AIA\d{{8}}_(\d{{4}})_{WAVE}\.fits', html.decode())))
    mins = {int(n[2:]): n for n in names if n[:2] == f"{t:%H}"}
    for m in TARGETS:
        cand = [k for k in mins if abs(k - m) <= 5.5]
        if not cand: continue
        k = min(cand, key=lambda k: abs(k - m)); b = get(d + f"AIA{t:%Y%m%d}_{mins[k]}_{WAVE}.fits")
        if b is None: continue
        try:
            r = reduce_bytes(b)
            if r is not None: out.append(r)
        except Exception as e:
            print("  bad frame", t, m, repr(e)[:60], flush=True)
    return out
os.makedirs(f"{OUT}/{year}", exist_ok=True); t0 = time.time(); day = dt.datetime(year, 1, 1); nf = 0
with ThreadPoolExecutor(NTH) as ex:
    while day.year == year:
        fn = f"{OUT}/{year}/{day:%Y%m%d}.npz"
        if not os.path.exists(fn):
            R = [r for rs in ex.map(hour, [day + dt.timedelta(hours=h) for h in range(24)]) for r in rs]
            if R:
                np.savez(fn + ".tmp.npz", tobs=np.array([r[0] for r in R]), crln=np.array([r[1] for r in R]), crlt=np.array([r[2] for r in R]),
                         disc=np.array([r[3] for r in R]), prof=np.stack([r[4] for r in R]), cnt=np.stack([r[5] for r in R]))
                os.replace(fn + ".tmp.npz", fn)
            else:
                np.savez(fn, tobs=np.zeros(0))
            nf += len(R)
            if day.day == 1 or day.day == 15: print(f"{day:%Y-%m-%d}: {nf} frames this run, {(time.time()-t0)/3600:.2f} h", flush=True)
        day += dt.timedelta(days=1)
print("DONE", year, nf, flush=True)
