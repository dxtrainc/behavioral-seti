#!/usr/bin/env python3
"""Mirror solar radio archives (2026-09-26) by walking each archive's own directory listings.
  norp  Nobeyama Radio Polarimeters, daily FITS (1, 2, 3.75, 9.4, 17, 35, 80 GHz; I and V in SFU; 0.1 s), 1994-
        solar.nro.nao.ac.jp/norp/fits/YYYY/MM/   -- open data; acknowledge NoRP (see policy_new.html)
  rstn  USAF Radio Solar Telescope Network, 1-s fixed-frequency flux (245 MHz - 15.4 GHz), NOAA NCEI,
        rstn-1-second/<site>/YYYY/MM/ for learmonth, palehua, sagamore-hill, san-vito
Files already present are skipped; downloads go through .part files.
Usage: radio_fetch.py norp|rstn OUTDIR FIRST_YEAR LAST_YEAR [THREADS]"""
import os, re, sys, time, urllib.request
from concurrent.futures import ThreadPoolExecutor
src, out, y0, y1 = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
nthr = int(sys.argv[5]) if len(sys.argv) > 5 else 2
ROOT = {"norp": ["https://solar.nro.nao.ac.jp/norp/fits/"],
        "rstn": [f"https://www.ngdc.noaa.gov/stp/space-weather/solar-data/solar-features/solar-radio/rstn-1-second/{s}/"
                 for s in ("learmonth", "palehua", "sagamore-hill", "san-vito")]}[src]
def listing(url):
    for k in range(3):
        try:
            with urllib.request.urlopen(url, timeout=60) as f: html = f.read().decode("latin-1")
            return re.findall(r'href="([^"?#/][^"?#]*)"', html)
        except Exception:
            time.sleep(5 * (k + 1))
    return []
jobs = []
for root in ROOT:
    site = root.rstrip("/").split("/")[-1]
    for y in range(y0, y1 + 1):
        for m in (x for x in listing(f"{root}{y}/") if re.fullmatch(r"\d\d/", x)):
            for f in listing(f"{root}{y}/{m}"):
                if f.endswith(".gz") and "/" not in f:
                    d = os.path.join(out, site if src == "rstn" else "", str(y))
                    jobs.append((f"{root}{y}/{m}{f}", os.path.join(d, f)))
    print(f"{site}: {len(jobs)} files listed so far", flush=True)
def one(job):
    url, dst = job
    if os.path.exists(dst): return 1
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    for k in range(3):
        try:
            with urllib.request.urlopen(url, timeout=300) as f: b = f.read()
            open(dst + ".part", "wb").write(b); os.replace(dst + ".part", dst); return 1
        except Exception:
            time.sleep(15 * (k + 1))
    return 0
t0 = time.time(); got = 0; n = len(jobs)
with ThreadPoolExecutor(nthr) as ex:
    for i, ok in enumerate(ex.map(one, jobs), 1):
        got += ok
        if i % 200 == 0 or i == n:
            el = time.time() - t0
            print(f"{i}/{n}  ok {got}  {el/3600:.2f} h  ETA {(n-i)*el/i/3600:.1f} h", flush=True)
print("DONE", flush=True)
