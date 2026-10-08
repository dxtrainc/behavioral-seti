#!/usr/bin/env python3
"""CLOCK-FREE characterisation of EOVSA 451-channel total-power spectra, Q2 2019 (prerequisite of Tests 10 and 11;
KEY_FAMILY_PREREG.txt requires drift removal, interference masks and antenna weighting to be fixed from a clock-free
characterisation BEFORE any key is folded). No clock phase is computed or used anywhere here.
Per antenna x polarization x channel: completeness, median power, 60-s noise (robust scatter of successive differences
of log power), interference score (fraction of 60-s points beyond 6 robust sigma), and day-to-day drift.
Usage: eovsa_auto_char.py AUTODIR OUT.npz [NPROC]"""
import os, sys, glob, numpy as np
from multiprocessing import Pool
D, OUT = sys.argv[1], sys.argv[2]; NP = int(sys.argv[3]) if len(sys.argv) > 3 else 24
files = sorted(glob.glob(os.path.join(D, "IDB*.npz")))
def load(f):
    z = np.load(f)
    if str(z["source"]) != "Sun": return None
    P = z["P"].astype(np.float32); ants = z["ants"]
    full = np.full((P.shape[0], 16, 2, P.shape[3]), np.nan, np.float32); full[:, ants[ants < 16]] = P[:, ants < 16]
    return z["t60"], full, z["sfreq"], os.path.basename(f)
with Pool(NP) as pool: parts = [r for r in pool.map(load, files, chunksize=20) if r is not None]
t = np.concatenate([p[0] for p in parts]); X = np.concatenate([p[1] for p in parts]); sf = parts[0][2]
scan = np.concatenate([np.full(len(p[0]), i) for i, p in enumerate(parts)])
o = np.argsort(t); t, X, scan = t[o], X[o], scan[o]; print(f"{len(parts)} solar scans of {len(files)} files; {len(t)} 60-s spectra; {X.shape}", flush=True)
L = np.log(np.where(X > 0, X, np.nan))
comp = np.mean(np.isfinite(L), 0)                                   # (16, 2, 451)
med = np.nanmedian(L, 0)
dL = np.diff(L, axis=0); gap = np.diff(t) * 1440 > 1.5; dL[gap] = np.nan   # successive minutes only
noise = 1.4826 * np.nanmedian(np.abs(dL - np.nanmedian(dL, 0)), 0) / np.sqrt(2)
day = np.floor(t - 0.3).astype(int); ud = np.unique(day)
dm = np.array([np.nanmedian(L[day == d], 0) for d in ud])           # daily median log power (days, 16, 2, 451)
drift = np.nanstd(dm, 0)
# baseline PER SCAN (10 min): attenuator / gain / elevation changes within a day are instrumental steps, not interference
us, sidx = np.unique(scan, return_inverse=True)
sm = np.array([np.nanmedian(L[sidx == i], 0) for i in range(len(us))]); res = L - sm[sidx]
scan_step = np.nanmedian(np.abs(np.diff(sm, axis=0)), 0)   # typical scan-to-scan jump
# INTERFERENCE (v3): narrowband RFI is a channel departing from its SPECTRAL neighbours, not a time excursion
# (the Sun's own power varies within minutes far beyond the 60-s difference noise). Spectral second difference:
sd = L[..., 1:-1] - 0.5 * (L[..., :-2] + L[..., 2:])
sig_ch = 1.4826 * np.nanmedian(np.abs(sd - np.nanmedian(sd, 0)), 0)                # per ant/pol/channel
sig_ref = np.nanmedian(sig_ch, -1, keepdims=True)                                   # typical over channels
spike = np.nanmean(np.abs(sd - np.nanmedian(sd, 0)) > 6 * sig_ref, 0)              # fraction of minutes with spikes
rfi = np.full(L.shape[1:], np.nan); rfi[..., 1:-1] = np.where(sig_ch > 3 * sig_ref, 1.0, spike)
np.savez_compressed(OUT, scan_step=scan_step, sfreq=sf, completeness=comp, median=med, noise60=noise, drift_daily=drift, rfi_frac=rfi, ndays=len(ud), nspec=len(t))
good = (comp > 0.5) & (rfi < 0.01)
print(f"days {len(ud)}; channels {len(sf)} ({sf[0]:.2f}-{sf[-1]:.2f} GHz)")
for a in range(16):
    c = comp[a].mean()
    if c < 0.05: print(f"  ant {a:2d}: no data"); continue
    print(f"  ant {a:2d}: completeness {c:.2f}; usable channels (comp>0.5, rfi<1%) XX {good[a,0].sum():3d} YY {good[a,1].sum():3d}; "
          f"median 60-s noise {np.nanmedian(noise[a]):.4f} (log); scan-to-scan step {np.nanmedian(scan_step[a]):.3f}; daily drift {np.nanmedian(drift[a]):.3f}")
bad = np.where(np.nanmedian(rfi, (0, 1)) > 0.01)[0]
print(f"channels with interference (median rfi > 1% across antennas): {len(bad)}: " + ", ".join(f"{sf[i]:.3f}" for i in bad[:40]))
print("DONE")
