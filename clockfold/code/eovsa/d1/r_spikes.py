#!/usr/bin/env python3
"""D1 Part R dry-gate diagnosis: spike dominance of the Part R delay series (build('quad'), exactly as eovsa_scale_d1.py),
per series and per band; caches T,Y,SID,BAND to d1/R_series_2019s.npz. Reporting only, no fold."""
import sys, os, numpy as np
sys.argv = ["eovsa_scale_d1.py", os.path.expanduser("~/eovsa/y2019s/red"), os.path.expanduser("~/radio/red"), "R", "1"]
sys.path.insert(0, os.path.expanduser("~/eovsa")); os.chdir(os.path.expanduser("~/eovsa"))
import eovsa_scale_d1 as E
T, Y, SID, BAND, BL, fc, NS = E.build("quad")
np.savez(os.path.expanduser("~/eovsa/d1/R_series_2019s.npz"), T=T, Y=Y, SID=SID, BAND=BAND)
rows = []
for s in range(len(BAND)):
    y = Y[SID == s]; t = T[SID == s]
    if len(y) < 100: continue
    med = np.median(y); mad = 1.4826 * np.median(np.abs(y - med)); z = np.abs(y - med) / mad; e = (y - med) ** 2
    top = np.sort(e)[::-1][:max(1, len(y) // 1000)].sum() / e.sum()
    rows.append((s, BAND[s], len(y), top, np.std(y) / mad, z.max(), np.mean(z > 5)))
r = np.array(rows)
print(f"{len(r)} series, {len(T)} bins, {NS} scans")
for b in range(4):
    q = r[r[:, 1] == b]
    print(f"band {fc[b]:.2f} GHz ({len(q)} series): top-0.1% share median {np.median(q[:,3]):.3f} max {q[:,3].max():.3f}; "
          f"rms/robust sigma median {np.median(q[:,4]):.2f}; max|z| median {np.median(q[:,5]):.0f}; frac>5sig median {100*np.median(q[:,6]):.2f}%")
print("compare: AIA disc 0.93 / 6.1 / 2700 / 1.5% (spike-dominated); AIA cells 0.017 / 1.02")
