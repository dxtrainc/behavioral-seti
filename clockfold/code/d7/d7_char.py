#!/usr/bin/env python3
"""D7 clock-free CHARACTERISATION (registered PRE-PROCESSING step; its outcome is fixed in AMENDMENT 3 before any key is applied).
Run only AFTER d7_manifest.py. No clock, no key, no fold: per UT day and per bin, from every EVS file:
 per day: minutes, minutes with FLAGS bit1 (MEGS-B missing) / bit0 (MEGS-A missing), SC_FLAGS != 0, good bins per minute (median);
 per bin and era (MEGS-A era to 2014-05-26, MEGS-B era after): fraction of minutes good (irr > 0, BIN_FLAGS 0), median log10 irr,
 robust sigma of minute-to-minute log differences, median per-day log level (for degradation steps / trends).
Outputs ~/slurm/d7/runs/char_*.npz and a text summary with the proposals Amendment 3 needs (used bins per era: good fraction
>= 0.9; segment boundaries; minute counts). Usage: d7_char.py YEAR (one job per year; then d7_char.py summary)"""
import os, sys, glob, numpy as np, datetime as dt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import d7_evs
D = os.environ.get("D7_DATA", os.path.expanduser("~/d7/data")); OUT = os.environ.get("D7_CHAR_OUT", os.path.expanduser("~/slurm/d7/runs"))   # env: tests only
if sys.argv[1] != "summary":
    Y = int(sys.argv[1]); days = []; nb = 5200; good = np.zeros(nb); nmin = 0; lsum = np.zeros(nb); dsig = []; dayLev = []
    for f in sorted(glob.glob(f"{D}/{Y}/*/EVS_L2B_*.fit.gz")):
        z = d7_evs.read_evs(f); n = len(z["tai"]); g = z["good"] & z["sc_clear"][:, None]
        L = np.where(g, np.log10(np.maximum(z["irr"], 1e-30)), np.nan)
        days.append((int(z["yyyydoy"][0]) if n else 0, n, int(z["megs_b_missing"].sum()), int(z["megs_a_missing"].sum()), int((~z["sc_clear"]).sum()),
                     float(np.median(g.sum(1))) if n else 0.0))
        good += g.sum(0); nmin += n; dayLev.append(np.nanmedian(L, 0) if n else np.full(nb, np.nan))
        if n > 1: dsig.append(1.4826 * np.nanmedian(np.abs(np.diff(L, axis=0) - np.nanmedian(np.diff(L, axis=0), 0)), 0))
    np.savez(f"{OUT}/char_{Y}.npz", lam=z["lam"], days=np.array(days), good=good, nmin=nmin, daylev=np.array(dayLev),
             dsig=np.nanmedian(np.array(dsig), 0) if dsig else np.full(nb, np.nan))
    print(f"{Y}: {len(days)} days, {nmin} minutes, median good bins/minute {np.median([d[5] for d in days]) if days else 0:.0f}")
else:
    fs = sorted(glob.glob(f"{OUT}/char_20??.npz")); A = [np.load(f) for f in fs]; lam = A[0]["lam"]
    era = lambda y: "A" if y < 2014 else ("mixed" if y == 2014 else "B")
    for e in ("A", "B"):
        sel = [z for f, z in zip(fs, A) if era(int(f[-8:-4])) == e]
        if not sel: continue
        gf = sum(z["good"] for z in sel) / max(sum(int(z["nmin"]) for z in sel), 1); use = gf >= 0.9
        print(f"era {e}: years {len(sel)}, minutes {sum(int(z['nmin']) for z in sel)}, bins good >= 90%: {use.sum()} "
              f"({lam[use].min() if use.any() else 0:.2f}-{lam[use].max() if use.any() else 0:.2f} nm)")
