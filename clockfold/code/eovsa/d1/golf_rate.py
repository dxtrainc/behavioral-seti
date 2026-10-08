#!/usr/bin/env python3
"""POST-HOC: the GOLF p-mode phase psi (golf_full MEAN, as kf_prep uses) per month of 2019: its rate (cycles per minute), the
implied k=4 bit length, and how smooth it is on 1-h scales (a phase that wanders inside an hour is what a 1-h running mean
and the fold both see)."""
import os, sys, numpy as np
sys.argv = ["fold_norp_pmode.py", os.path.expanduser("~/radio/red"), "8"]; sys.path.insert(0, os.path.expanduser("~/radio"))
import fold_norp_pmode as F
tg, phm, gm = F.golf_full("MEAN"); _, _, g1 = F.golf_full("PM1"); _, _, g2 = F.golf_full("PM2"); gp = gm | g1 | g2
D0 = np.datetime64("2010-01-01"); print(f"GOLF MEAN phase: {len(tg)} samples, step {F.DTG} s")
for m in range(2, 13):
    a = float((np.datetime64(f"2019-{m:02d}-01") - D0).astype(int)); b = float((np.datetime64(f"2019-{m+1:02d}-01" if m < 12 else "2020-01-01") - D0).astype(int))
    s = (tg >= a) & (tg < b) & ~gp
    if s.sum() < 100: print(f"  2019-{m:02d}: {s.sum()} good samples"); continue
    t, ph = tg[s], phm[s]; rate = np.polyfit(t, ph, 1)[0] / 1440            # cycles per minute
    dt = np.diff(t) * 86400; d = np.diff(ph) / np.maximum(dt, 1e-9) * 60      # local cycles per minute
    ok = dt <= 2 * F.DTG
    print(f"  2019-{m:02d}: good {s.mean() if False else s.sum()} samples, mean rate {rate:.4f} cyc/min = {1/rate:.2f} min/cycle; "
          f"k=4 bit {4/rate:.1f} min; local rate 5/50/95% {np.percentile(d[ok],5):.3f}/{np.median(d[ok]):.3f}/{np.percentile(d[ok],95):.3f}; gap fraction {gp[(tg>=a)&(tg<b)].mean():.3f}")
