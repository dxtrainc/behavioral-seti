#!/usr/bin/env python3
"""Low-memory combine (2026-09-25): join yearly reduced files into a DIRECTORY of .npy arrays, with cells stored
CELL-MAJOR (n_cells x n_frames, float32) so each cell's multi-year series is one contiguous block that fold_fine.py
memory-maps. Peak memory is about one year's data, not the whole record plus a concatenated copy (the old combine
peaked near 75 GB on the fine grid). Years must be given in time order; frames within a year are already sorted.
The Carrington phase phic is time-anchored as in combine_years.py.
Usage: combine_mm.py OUTDIR IN1.npz IN2.npz ..."""
import sys, os, datetime as dt
import numpy as np
out, files = sys.argv[1], sys.argv[2:]
os.makedirs(out, exist_ok=True); T0 = dt.datetime(2010, 1, 1)
sizes, shape = [], None
for f in files:                                               # pass 1: sizes only (no full loads kept)
    with np.load(f) as Z: sizes.append(len(Z["t"])); shape = Z["cell"].shape[1:]
N, NC = sum(sizes), int(np.prod(shape))
cellT = np.lib.format.open_memmap(os.path.join(out, "cellT.npy"), mode="w+", dtype=np.float32, shape=(NC, N))
muT = np.lib.format.open_memmap(os.path.join(out, "muT.npy"), mode="w+", dtype=np.float32, shape=(NC, N))
small = {k: np.empty(N) for k in ("t", "tobs", "crln", "crlt", "disc")}
o = 0
for f, n in zip(files, sizes):                                # pass 2: one year at a time
    with np.load(f) as Z:
        off = (dt.datetime.fromisoformat(str(Z["t0"])) - T0).total_seconds() / 86400
        small["t"][o:o + n] = Z["t"] + off; small["tobs"][o:o + n] = (Z["tobs"] if "tobs" in Z else Z["t"]) + off
        for k in ("crln", "crlt", "disc"): small[k][o:o + n] = Z[k]
        cellT[:, o:o + n] = Z["cell"].reshape(n, NC).T; muT[:, o:o + n] = Z["mu"].reshape(n, NC).T
    o += n; print(f"{f}: {n} frames", flush=True)
cellT.flush(); muT.flush(); del cellT, muT
frac = (-small["crln"] / 360.0) % 1.0
small["phic"] = frac + np.round(small["tobs"] / 27.2753 - frac)
for k, v in small.items(): np.save(os.path.join(out, k + ".npy"), v)
np.save(os.path.join(out, "grid.npy"), np.array(shape))
print(f"{out}: {N} frames x {NC} cells; t {small['tobs'][0]:.1f}-{small['tobs'][-1]:.1f} d")
