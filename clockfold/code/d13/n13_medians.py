"""Per-line medians mv (velocity, km/s) and mr (relative depth) over exactly the exposures in the D13 series (same selection
as n13_series_big.py: good, EXTSNR >= 150, first good row per file, Amendment 2 days excluded). Clock-free. -> OUT/mv.npy, mr.npy"""
import sys, os, glob, datetime as dt, numpy as np
ND, OUT, EXF = sys.argv[1:4]; EXCL = set(open(EXF).read().split())
fs = sorted(glob.glob(f"{ND}/*.npz") + glob.glob(f"{ND}/*/*.npz")); seen = set(); V = []; R = []
for f in fs:
    z = np.load(f); good = np.isfinite(z["bjd"]) & (np.isfinite(z["v"]).mean(1) >= 0.5) & (z["snr50"] >= 150); ks = []
    for k, name in enumerate(z["files"]):
        name = str(name)
        if not good[k] or name in seen: continue
        seen.add(name)
        if dt.datetime.strptime(name[7:22], "%Y%m%dT%H%M%S").date().isoformat() in EXCL: continue
        ks.append(k)
    if ks: V.append(z["v"][ks]); R.append(z["rdepth"][ks])
V = np.vstack(V); R = np.vstack(R); print("rows", len(V), flush=True)
mv = np.array([np.nanmedian(V[:, c:c + 128].astype(float), 0) for c in range(0, V.shape[1], 128)], dtype=object)
mv = np.concatenate(list(mv)); mr = np.concatenate([np.nanmedian(R[:, c:c + 128].astype(float), 0) for c in range(0, R.shape[1], 128)])
np.save(f"{OUT}/mv.npy", mv.astype(float)); np.save(f"{OUT}/mr.npy", mr); print("mr: median %.4f, 1-99%% %s" % (np.nanmedian(mr), np.nanpercentile(mr, [1, 99]).round(4)))
