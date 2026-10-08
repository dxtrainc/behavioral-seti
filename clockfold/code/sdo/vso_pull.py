#!/usr/bin/env python3
"""Pull full-resolution AIA level-1 frames through the VSO/NASA mirror (sdo7.nascom.nasa.gov drms_export.cgi),
which needs no JSOC export registration. Records are addressed by T_REC in TAI seconds since 1977.0. The UV series
is on a 24 s grid; 1167609690 = 2014-01-01T00:00:30 TAI. The mirror builds each file on request and serves them
roughly one at a time (~95 frames/hour measured 2026-09-23), so a few connections are enough.
Usage: vso_pull.py WAVE FIRST_REC CADENCE_S N OUTDIR [THREADS]"""
import os, sys, time, urllib.request
from concurrent.futures import ThreadPoolExecutor
wave, first, cad, n, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
nthr = int(sys.argv[6]) if len(sys.argv) > 6 else 4
series = "aia__lev1"
os.makedirs(out, exist_ok=True)
URL = "https://sdo7.nascom.nasa.gov/cgi-bin/drms_export.cgi?series={s};compress=rice;record={w}_{r}-{r}"
def one(r):
    dst = os.path.join(out, f"aia_lev1_{wave}_{r}.fits")
    if os.path.exists(dst): return 1
    for k in range(3):
        try:
            with urllib.request.urlopen(URL.format(s=series, w=wave, r=r), timeout=1200) as f: b = f.read()
            if len(b) > 1e6:
                open(dst + ".part", "wb").write(b); os.replace(dst + ".part", dst); return 1
        except Exception:
            pass
        time.sleep(30 * (k + 1))
    return 0
t0 = time.time(); got = 0
recs = [first + cad * i for i in range(n)]
with ThreadPoolExecutor(nthr) as ex:
    for i, ok in enumerate(ex.map(one, recs), 1):
        got += ok
        if i % 25 == 0 or i == n:
            el = time.time() - t0
            print(f"{i}/{n}  ok {got}  {el/3600:.2f} h  ETA {(n-i)*el/i/3600:.1f} h", flush=True)
print("DONE", flush=True)
