#!/usr/bin/env python3
"""Join yearly reduced AIA files into one record on a common time axis (days since 2010-01-01 00:00).
The Carrington phase is stored as phic, in whole cycles: the fractional part comes from each frame's measured CRLN_OBS,
and the integer part is anchored to TIME via the mean synodic Carrington period. An unwrap across a multi-day data gap
could otherwise slip whole cycles. That is harmless for integer harmonics of the Carrington clock itself, but not for
clocks derived from it at other rates.
Usage: combine_years.py OUT.npz [END_DATE yyyy-mm-dd] IN1.npz IN2.npz ..."""
import sys, datetime as dt
import numpy as np
out = sys.argv[1]; args = sys.argv[2:]
end = None
if args and len(args[0]) == 10 and args[0][4] == "-":
    end = (dt.datetime.fromisoformat(args[0]) - dt.datetime(2010, 1, 1)).total_seconds() / 86400; args = args[1:]
T0 = dt.datetime(2010, 1, 1)
parts = {k: [] for k in ("t", "tobs", "crln", "crlt", "disc", "cell", "mu")}
for f in args:
    Z = np.load(f)
    off = (dt.datetime.fromisoformat(str(Z["t0"])) - T0).total_seconds() / 86400
    parts["t"].append(Z["t"] + off); parts["tobs"].append((Z["tobs"] if "tobs" in Z else Z["t"]) + off)
    for k in ("crln", "crlt", "disc", "cell", "mu"): parts[k].append(Z[k])
    print(f"{f}: {len(Z['t'])} frames", flush=True)
C = {k: np.concatenate(v) for k, v in parts.items()}
o = np.argsort(C["tobs"]); C = {k: v[o] for k, v in C.items()}
if end is not None:
    keep = C["tobs"] < end; C = {k: v[keep] for k, v in C.items()}
frac = (-C["crln"] / 360.0) % 1.0
pred = C["tobs"] / 27.2753                                   # mean synodic Carrington rotation
C["phic"] = frac + np.round(pred - frac)                     # integer cycles from time, fraction from the measurement
np.savez(out, t0="2010-01-01 00:00:00", clat=np.arange(-55, 56, 10), clon=np.arange(5, 360, 10), **C)
print(f"{out}: {len(C['t'])} frames, {C['tobs'][0]:.1f}-{C['tobs'][-1]:.1f} d, phase span {C['phic'][-1]-C['phic'][0]:.1f} rotations")
