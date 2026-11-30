#!/usr/bin/env python3
"""Clock-free: for every EVS file, the minutes passing segment B's rule (FLAGS bit 1 clear, SC clear, every A4 bin good): their
times t = day(YYYYDOY) + SOD/86400; report files whose kept times are not strictly increasing, fall outside the file's own day,
or overlap the previous file's. Usage: d7_timecheck.py [workers]"""
import os, sys, glob, datetime as dt, numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import d7_evs
SEG = sys.argv[2] if len(sys.argv) > 2 else "B"; BIT = {"A": 1, "B": 2}[SEG]
UI = np.flatnonzero(np.load(os.path.expanduser("~/d7/d7_segments_a4.npz"))[f"used{SEG}"]); E = dt.date(2010, 1, 1)
def one(f):
    z = d7_evs.read_evs(f); sel = ((z["flags"] & BIT) == 0) & z["sc_clear"] & z["good"][:, UI].all(1)
    yd = z["yyyydoy"]; d = np.array([(dt.date(int(v) // 1000, 1, 1) + dt.timedelta(days=int(v) % 1000 - 1) - E).days for v in yd])
    t = d + z["sod"] / 86400.0; fd = (dt.date(int(f[-21:-17]), 1, 1) + dt.timedelta(days=int(f[-17:-14]) - 1) - E).days
    ts = t[sel]; return f[-26:], int(sel.sum()), int((np.diff(ts) <= 0).sum()), int(((ts < fd) | (ts >= fd + 1)).sum()), float(ts.min()) if len(ts) else np.nan, float(ts.max()) if len(ts) else np.nan, int((np.diff(t) <= 0).sum())
fs = sorted(glob.glob(os.path.expanduser("~/d7/data/20??/???/EVS_L2B_*.fit.gz")))
if SEG == "A": fs = [f for f in fs if "2010120" <= f[-21:-14] <= "2014146"]
with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 24) as p: R = p.map(one, fs, chunksize=4)
bad = [r for r in R if r[2] or r[3]]; prev = None; ov = []
for r in R:
    if r[1] and prev is not None and r[4] <= prev[5]: ov.append((prev[0], r[0], prev[5], r[4]))
    if r[1]: prev = r
print(f"files {len(R)}; with non-increasing kept times: {sum(1 for r in R if r[2])}; with kept times outside own day: {sum(1 for r in R if r[3])}; "
      f"overlapping the previous kept file: {len(ov)}; files with non-increasing times overall (all minutes): {sum(1 for r in R if r[6])}")
for r in bad[:8]: print("  ", r[0], "kept", r[1], "non-incr", r[2], "outside-day", r[3], "t %.5f..%.5f" % (r[4], r[5]))
for o in ov[:8]: print("   overlap", o)
