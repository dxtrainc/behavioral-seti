"""HMI comb diagnostic 3 (post-hoc): for each comb line f, per-cell complex amplitude (all visible samples), then the azimuthal
winding m maximising |mean_j A_j exp(i m lon_j)| / mean|A_j| per latitude row. Observer-frame equivalent f_obs = f - m*f_syn."""
import numpy as np
Z = np.load("/home/dxtra/d6/combhmiV_all.npz", allow_pickle=True)
t, cell, mu, clat, clon = Z["t"], Z["cell"].astype(np.float64), Z["mu"], Z["clat"], Z["clon"]
FS = 1 / 27.2753; lonr = np.radians(clon); M = np.arange(-60, 61); E = np.exp(1j * M[:, None] * lonr[None, :])
rows = [i for i, la in enumerate(clat) if -45 <= la <= 25]
Y = {}
for i in rows:
    for j in range(len(clon)):
        ok = (mu[:, i, j] > 0.3) & np.isfinite(cell[:, i, j])
        if ok.sum() >= 20000: y = cell[ok, i, j]; Y[(i, j)] = (t[ok], y - np.convolve(y, np.ones(25) / 25, "same"))
for f in (1.11000, 1.14667, 1.18333, 1.22000, 1.25667, 1.29333, 1.92665, 1.0, 11.98):
    out = []
    for i in rows:
        A = np.array([np.mean(Y[(i, j)][1] * np.exp(-2j * np.pi * f * Y[(i, j)][0])) if (i, j) in Y else np.nan for j in range(len(clon))])
        g = np.isfinite(A)
        if g.sum() < 30: continue
        coh = np.abs((E[:, g] * A[g]).mean(1)) / np.abs(A[g]).mean(); k = int(np.argmax(coh))
        out.append((int(clat[i]), int(M[k]), round(float(coh[k]), 2), round(float(np.sort(coh)[-2]), 2), round(f - M[k] * FS, 5), round(2 * float(np.abs(A[g]).mean()), 2)))
    ms = [o[1] for o in out]
    print(f"f {f:.5f}: best m by row {ms}; coherence {[o[2] for o in out]} (2nd best {[o[3] for o in out]}); f_obs {sorted(set(o[4] for o in out))}; mean cell amp m/s {[o[5] for o in out]}", flush=True)
