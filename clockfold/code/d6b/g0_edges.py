"""G0 failure debug 2 (post-hoc): with the folding cut mu > 0.6, is the daily artifact concentrated at the edges of each cell's
visible runs? |W_h| by CMD (4-deg bins) and the amplitude of samples within 12 h of a run edge vs the interior."""
import numpy as np, os
U = np.load(os.path.expanduser("~/d6/combhmiV_all.npz")); t = U["tobs"]; crln = U["crln"]; clat = U["clat"]
hp = lambda y: y - np.convolve(y, np.ones(25) / 25, "same")
for i in (5, 3):
    V = U["cell"][:, i, :].astype(float); MU = U["mu"][:, i, :]
    cmd = (((10.0 * (np.arange(36)[None, :] + 0.5) - crln[:, None] + 180.0) % 360.0) - 180.0); BE = np.arange(-60, 61, 4)
    for h in (1, 2):
        num = np.zeros(len(BE) - 1, complex); den = np.zeros(len(BE) - 1); ed = [0j, 0]; mid = [0j, 0]
        for j in range(36):
            ok = (MU[:, j] > 0.6) & np.isfinite(V[:, j]); idx = np.flatnonzero(ok); y = hp(V[ok, j]); c = y * np.exp(-2j * np.pi * h * t[ok])
            b = np.digitize(cmd[ok, j], BE) - 1; m = (b >= 0) & (b < len(BE) - 1); np.add.at(num, b[m], c[m]); np.add.at(den, b[m], 1)
            brk = np.flatnonzero(np.diff(idx) > 3); starts = np.r_[0, brk + 1]; ends = np.r_[brk, len(idx) - 1]; near = np.zeros(len(idx), bool)
            for s, e in zip(starts, ends): near[s:min(s + 12, e + 1)] = True; near[max(e - 11, s):e + 1] = True
            ed[0] += c[near].sum(); ed[1] += near.sum(); mid[0] += c[~near].sum(); mid[1] += (~near).sum()
        W = 2 * np.abs(num / np.maximum(den, 1))
        print(f"lat {clat[i]:+d} h={h}: |W| by CMD (4-deg bins -60..60): {np.round(W, 1).tolist()}")
        print(f"   samples within 12 h of a run edge: amp {2*abs(ed[0]/ed[1]):.1f} m/s (n {ed[1]}); interior {2*abs(mid[0]/mid[1]):.1f} m/s (n {mid[1]})", flush=True)
