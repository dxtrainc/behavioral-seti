"""D6b G0 failure diagnostic (post-hoc, after G0 FAILED; changes nothing registered): what remains at 1.9267 c/d after R?"""
import numpy as np, os
U = np.load(os.path.expanduser("~/d6/combhmiV_all.npz")); C = np.load(os.path.expanduser("~/d6b/combhmiV_d6b.npz"))
t = U["tobs"]; clat, clon = U["clat"], U["clon"]; FS = 1 / 27.2753; lonr = np.radians(clon); M = np.arange(-40, 41)
hp = lambda y: y - np.convolve(y, np.ones(25) / 25, "same"); yr = np.floor(2010 + t / 365.25).astype(int)
for i in [1, 3, 5, 7]:
    u = U["cell"][:, i, :].astype(float); c = C["cell"][:, i, :].astype(float); mu = U["mu"][:, i, :]
    for name, X in (("uncorr", u), ("corr", c)):
        for f in (1.92667, 2.0 - FS, 2.0 + FS, 2.0 + 2 * FS, 1.0 + 2 * FS):
            A = []; Ay = {}
            for j in range(36):
                ok = (mu[:, j] > 0.3) & np.isfinite(u[:, j]) & np.isfinite(c[:, j]); y = hp(X[ok, j]); e = np.exp(-2j * np.pi * f * t[ok])
                A.append(np.mean(y * e))
                for Y in (2011, 2014, 2017, 2020, 2023):
                    s = yr[ok] == Y; Ay.setdefault(Y, []).append(2 * abs(np.mean(y[s] * e[s])) if s.sum() > 500 else np.nan)
            A = np.array(A); coh = np.abs((np.exp(1j * M[:, None] * lonr[None, :]) * A[None, :]).mean(1)) / np.abs(A).mean(); k = np.argmax(coh)
            print(f"lat {clat[i]:+3d} {name:6s} f {f:.5f}: amp {2*np.abs(A).mean():6.2f} m/s, winding m {M[k]:+d} (mod 36) coh {coh[k]:.2f}; by year "
                  + " ".join(f"{Y}:{np.nanmean(v):.1f}" for Y, v in Ay.items()), flush=True)
