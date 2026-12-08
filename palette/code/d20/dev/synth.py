# D20 rehearsal helper: a SYNTHETIC star table. Every star of the given preparation is given the one-star values
# (c, error, G scatter, transits) of a random feasibility star of similar apparent G (0.5-mag bin; nearest filled bins otherwise).
import numpy as np, os, sys
F = np.load(os.path.expanduser("~/d20/feas_stars.npz")); Z = np.load(os.path.join(os.path.expanduser(sys.argv[1]), "prep.npz")); rng = np.random.default_rng([20, 9])
ok = np.isfinite(F["c"]); idx = np.where(ok)[0]; fb = np.floor(F["G"][ok] / 0.5).astype(int); zb = np.clip(np.floor(Z["g"] / 0.5).astype(int), fb.min(), fb.max())
pick = np.zeros(len(zb), int)
for b in np.unique(zb):
    pool = idx[fb == b]; d = 0
    while len(pool) < 5:
        d += 1; pool = idx[np.abs(fb - b) <= d]
    m = zb == b; pick[m] = rng.choice(pool, m.sum())
np.savez(sys.argv[2], sid=Z["sid"].astype(np.int64), **{k: F[k][pick] for k in ("c", "ec", "sg", "n")})
print("synthetic star table written", len(pick))
