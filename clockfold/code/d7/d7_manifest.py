#!/usr/bin/env python3
"""D7 AMENDMENT 2 (2): completeness + manifest BEFORE any file is opened for content. Walks ~/d7/data/YYYY/DDD/, classifies every
day 2010-04-30 .. LAST (EVS+EVL / EVL only / EVS only / absent), lists file names not matching the 008_01 pattern, writes
d7_manifest.sha256 (sha256 of every .fit.gz; content is read only as bytes for hashing, never parsed) and hashes the manifest.
Usage: d7_manifest.py LAST_YYYY-MM-DD"""
import os, sys, re, hashlib, datetime as dt
D = os.path.expanduser("~/d7/data"); last = dt.date.fromisoformat(sys.argv[1]); d = dt.date(2010, 4, 30)
cls = {"EVS+EVL": 0, "EVL only": 0, "EVS only": 0, "absent": 0}; odd = []; lines = []
while d <= last:
    sub = f"{D}/{d.year}/{d.timetuple().tm_yday:03d}"; fs = sorted(f for f in os.listdir(sub) if f.endswith(".fit.gz")) if os.path.isdir(sub) else []
    s = any(f.startswith("EVS") for f in fs); l = any(f.startswith("EVL") for f in fs)
    cls["EVS+EVL" if s and l else "EVL only" if l else "EVS only" if s else "absent"] += 1
    for f in fs:
        if not re.fullmatch(r"EV[SL]_L2B_\d{7}_008_01\.fit\.gz", f): odd.append(f"{sub}/{f}")
        h = hashlib.sha256()
        with open(f"{sub}/{f}", "rb") as fh:
            for blk in iter(lambda: fh.read(1 << 22), b""): h.update(blk)
        lines.append(f"{h.hexdigest()}  {sub}/{f}")
    d += dt.timedelta(days=1)
open(os.path.expanduser("~/d7/d7_manifest.sha256"), "w").write("\n".join(lines) + "\n")
mh = hashlib.sha256(open(os.path.expanduser("~/d7/d7_manifest.sha256"), "rb").read()).hexdigest()
print(f"days 2010-04-30..{last}: {cls}; files {len(lines)}; non-008_01 names {len(odd)} {odd[:5]}; manifest sha256 {mh}")
