#!/usr/bin/env python3
"""POST-HOC: data presence in the registered prep's p-mode array per antenna and quarter: fraction of (minute x used channel)
cells that are finite. The injection lands only where data exist, so a quarter with antennas or channels missing carries
less injected signal."""
import numpy as np, sys
Z = np.load(sys.argv[1]); t = Z["t"]; used = Z["used"]; Y = Z["Ypm"]; A = Y.shape[1]; D0 = np.datetime64("2010-01-01")
qs = [("Q1", "2019-02-23", "2019-04-01"), ("Q2", "2019-04-01", "2019-07-01"), ("Q3", "2019-07-01", "2019-10-01"), ("Q4", "2019-10-01", "2020-01-01")]
print("finite fraction of used cells (XX/YY) per antenna; quarter minutes")
print("ant  " + "  ".join(f"{q:>11s}" for q, _, _ in qs))
tot = {q: [] for q, _, _ in qs}
for a in range(A):
    row = []
    for q, a0, b0 in qs:
        s = (t >= float((np.datetime64(a0) - D0).astype(int))) & (t < float((np.datetime64(b0) - D0).astype(int))); fr = []
        for p in range(2):
            u = used[a, p]; fr.append(np.isfinite(Y[s][:, a, p][:, u]).mean() if u.any() else np.nan)
        row.append(f"{fr[0]:.2f}/{fr[1]:.2f}"); tot[q].append(np.nanmean(fr))
    print(f"{a:3d}  " + "  ".join(f"{x:>11s}" for x in row))
for q, a0, b0 in qs:
    s = (t >= float((np.datetime64(a0) - D0).astype(int))) & (t < float((np.datetime64(b0) - D0).astype(int)))
    print(f"{q}: {s.sum()} minutes; mean finite fraction over antennas {np.nanmean(tot[q]):.2f}; antennas with > 50% {int(np.sum(np.array(tot[q]) > 0.5))}/{A}")
