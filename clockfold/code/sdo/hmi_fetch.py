#!/usr/bin/env python3
"""Fetch the hourly 1024x1024 HMI line-of-sight magnetograms (hmi.M_720s, Gauss, rice-compressed, ~1 MB each) that
JSOC publishes openly at jsoc1.stanford.edu/data/hmi/fits/YYYY/MM/DD/ -- no export registration needed.
Usage: hmi_fetch.py YEAR OUTDIR [THREADS] [NDAYS]"""
import os, sys, time, datetime as dt, urllib.request
from concurrent.futures import ThreadPoolExecutor
year, out = int(sys.argv[1]), sys.argv[2]
nthr = int(sys.argv[3]) if len(sys.argv) > 3 else 4
ndays = int(sys.argv[4]) if len(sys.argv) > 4 else 366
BASE = "https://jsoc1.stanford.edu/data/hmi/fits/{d:%Y/%m/%d}/hmi.M_720s.{d:%Y%m%d_%H}0000_TAI.fits"
os.makedirs(out, exist_ok=True)
d0 = dt.datetime(year, 1, 1)
recs = [d0 + dt.timedelta(hours=h) for h in range(24 * ndays)]
recs = [d for d in recs if d.year == year]
def one(d):
    dst = os.path.join(out, f"hmi_M_{d:%Y%m%d_%H}.fits")
    if os.path.exists(dst): return 1
    for k in range(3):
        try:
            with urllib.request.urlopen(BASE.format(d=d), timeout=120) as f: b = f.read()
            if len(b) > 2e5:
                open(dst + ".part", "wb").write(b); os.replace(dst + ".part", dst); return 1
            return 0                                     # small body = no record for that hour
        except urllib.error.HTTPError as e:
            if e.code == 404: return 0
        except Exception:
            pass
        time.sleep(10 * (k + 1))
    return 0
t0 = time.time(); got = 0; n = len(recs)
with ThreadPoolExecutor(nthr) as ex:
    for i, ok in enumerate(ex.map(one, recs), 1):
        got += ok
        if i % 500 == 0 or i == n:
            el = time.time() - t0
            print(f"{i}/{n}  ok {got}  {el/3600:.2f} h  ETA {(n-i)*el/i/3600:.2f} h", flush=True)
print("DONE", flush=True)
