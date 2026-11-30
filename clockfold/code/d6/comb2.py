"""HMI comb diagnostic 2 (post-hoc): complex demodulation of each Carrington cell at candidate carriers, binned by the cell's
own central-meridian distance (no cell crossing). Detector-fixed pattern -> every cell in a row sees the same complex A(CMD)
(coherence ~1); a pattern on the Sun -> it varies with Carrington longitude. Also per-epoch (2010-17 vs 2018-25) phase."""
import numpy as np
Z = np.load("/home/dxtra/d6/combhmiV_all.npz", allow_pickle=True)
t, crln, cell, mu, clat, clon = Z["t"], Z["crln"], Z["cell"].astype(np.float64), Z["mu"], Z["clat"], Z["clon"]
cmd = ((clon[None, :] - crln[:, None] + 180) % 360) - 180; B = np.arange(-60, 61, 10); half = t < np.median(t)
rng = np.random.default_rng(3)
for f0 in (1.18333, 1.22000, 1.25667, 1.92665, 1.0, 1.31987, 1.15):
    print(f"carrier {f0:.5f} c/d")
    for i, la in enumerate(clat):
        if not -45 <= la <= 25: continue
        A = np.full((len(clon), len(B) - 1), np.nan + 0j); Ah = np.full((2, len(clon)), np.nan + 0j)
        for j in range(len(clon)):
            ok = (mu[:, i, j] > 0.3) & np.isfinite(cell[:, i, j])
            if ok.sum() < 20000: continue
            y = cell[ok, i, j]; y = y - np.convolve(y, np.ones(25) / 25, "same")      # ~1-day high-pass along the visible samples
            c = y * np.exp(-2j * np.pi * f0 * t[ok]); b = np.digitize(cmd[ok, j], B) - 1
            for q in range(len(B) - 1):
                s = b == q
                if s.sum() > 500: A[j, q] = c[s].mean()
            for hh in (0, 1):
                s = half[ok] == bool(hh)
                if s.sum() > 500: Ah[hh, j] = c[s].mean()
        good = np.isfinite(A).all(1)
        if good.sum() < 10: continue
        Ag = A[good]; coh = np.abs(Ag.mean(0)) / np.abs(Ag).mean(0)                 # across-longitude coherence per CMD bin
        # null: same with each cell's complex A rotated by a random phase
        nul = np.abs((Ag * np.exp(2j * np.pi * rng.random((Ag.shape[0], 1)))).mean(0)) / np.abs(Ag).mean(0)
        amp = 2 * np.abs(Ag.mean(0))                                                  # m/s of the common (detector-frame) part
        hp = np.angle(np.nanmean(Ah[1, good]) / np.nanmean(Ah[0, good]), deg=True)
        print(f"  lat {la:+3d} cells {good.sum():2d}: coherence {np.round(coh, 2).tolist()}  (null ~{nul.mean():.2f}); common amp m/s {np.round(amp, 2).tolist()}; half2-half1 phase {hp:+.0f} deg")
