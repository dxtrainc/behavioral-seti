#!/usr/bin/env python3
"""Fetch the AIA synoptic (level 1.5, 1024^2, 2.4"/px) frames for one channel and year,
one per ~12 minutes: for each hour, read the JSOC listing and keep the frame nearest
minutes 0/12/24/36/48. Resumable (skips files on disk; writes .part then renames).
Usage: aia_fetch.py YEAR WAVE OUTDIR [THREADS] [NDAYS] [CADENCE_MIN]"""
import os, re, sys, time, datetime as dt, urllib.request
from concurrent.futures import ThreadPoolExecutor
BASE = "https://jsoc1.stanford.edu/data/aia/synoptic"
year, wave, out = int(sys.argv[1]), sys.argv[2].zfill(4), sys.argv[3]
nthr = int(sys.argv[4]) if len(sys.argv) > 4 else 6
NDAYS = int(sys.argv[5]) if len(sys.argv) > 5 else 366          # optional: only the first NDAYS days
CAD = int(sys.argv[6]) if len(sys.argv) > 6 else 12               # optional: cadence in minutes (2 = every synoptic frame)
os.makedirs(out, exist_ok=True)
TARGETS = None                                                    # set from CAD below

def get(url, tries=4):
    for k in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r: return r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404: return None
        except Exception:
            pass
        time.sleep(5 * (k + 1))
    return None

def hour(t):
    d = f"{BASE}/{t:%Y/%m/%d}/H{t:%H}00/"
    html = get(d)
    if not html: return 0, 0, 1
    names = sorted(set(re.findall(rf'AIA\d{{8}}_(\d{{4}})_{wave}\.fits', html.decode())))
    mins = {int(n[2:]): n for n in names if n[:2] == f"{t:%H}"}
    got = miss = 0
    for m in TARGETS:
        cand = [k for k in mins if abs(k - m) <= max(CAD // 2 - 0.5, 0.5)]
        if not cand: miss += 1; continue
        k = min(cand, key=lambda k: abs(k - m))
        fn = f"AIA{t:%Y%m%d}_{mins[k]}_{wave}.fits"; dst = os.path.join(out, fn)
        if os.path.exists(dst): got += 1; continue
        b = get(d + fn)
        if b is None: miss += 1; continue
        open(dst + ".part", "wb").write(b); os.replace(dst + ".part", dst); got += 1
    return got, miss, 0

TARGETS = tuple(range(0, 60, CAD))
hours = []
t = dt.datetime(year, 1, 1)
while t.year == year and (t - dt.datetime(year, 1, 1)).days < NDAYS:
    hours.append(t); t += dt.timedelta(hours=1)
t0 = time.time(); G = M = E = 0
with ThreadPoolExecutor(nthr) as ex:
    for i, (g, m, e) in enumerate(ex.map(hour, hours), 1):
        G += g; M += m; E += e
        if i % 24 == 0 or i == len(hours):
            el = time.time() - t0
            print(f"{i}/{len(hours)} h  files {G}  missing {M}  bad-hours {E}  {el/60:.1f} min  ETA {(len(hours)-i)*el/i/3600:.1f} h", flush=True)
print("DONE", flush=True)
