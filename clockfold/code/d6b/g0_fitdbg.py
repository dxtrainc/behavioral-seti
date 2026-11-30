"""G0 failure debug (post-hoc): in one row, the 12-h detector pattern W2(CMD) from 16-yr demodulation (comb4 method) vs what the
registered per-window fit R returns, window by window; and the same fit applied to the 25-sample high-passed series."""
import numpy as np, os, sys
sys.path.insert(0, os.path.expanduser("~/d6b")); import d6b_correct as R
from numpy.polynomial import chebyshev as C
U = np.load(os.path.expanduser("~/d6/combhmiV_all.npz")); t = U["tobs"]; i = 5
V = U["cell"][:, i, :].astype(float); MU = U["mu"][:, i, :].astype(float); crln = U["crln"]
cmd = (((10.0 * (np.arange(36)[None, :] + 0.5) - crln[:, None] + 180.0) % 360.0) - 180.0); X = np.clip(cmd / 75, -1, 1)
hp = lambda y: y - np.convolve(y, np.ones(25) / 25, "same")
# 16-yr W2 by CMD (comb4 method), at x grid
BE = np.linspace(-1, 1, 31); num = np.zeros(30, complex); den = np.zeros(30)
for j in range(36):
    ok = (MU[:, j] > 0.3) & np.isfinite(V[:, j]); y = hp(V[ok, j]); b = np.clip(np.digitize(X[ok, j], BE) - 1, 0, 29)
    c = y * np.exp(-4j * np.pi * t[ok]); np.add.at(num, b, c); np.add.at(den, b, 1)
W2 = 2 * num / np.maximum(den, 1); xc = 0.5 * (BE[1:] + BE[:-1])
print("16-yr W2 |amp| m/s by x:", np.round(np.abs(W2), 1).tolist())
w = np.floor(t / 27).astype(int)
def fitW(Vw, Mw, Xw, tw, hpass):
    fit = np.isfinite(Vw) & (Mw > 0.3); ti, ji = np.nonzero(fit)
    vals = Vw[ti, ji].copy()
    if hpass:
        vals = np.full(Vw.shape, np.nan); 
        for j in range(36):
            ok = fit[:, j]
            if ok.sum() > 30: vals[ok, j] = hp(Vw[ok, j])
        vals = vals[ti, ji]; good = np.isfinite(vals); ti, ji, vals = ti[good], ji[good], vals[good]
    Tp, D = R.design_daily(Xw[ti, ji], tw[ti]); A = np.concatenate([np.eye(36)[ji], Tp, D], 1)
    co = np.linalg.lstsq(A, vals, rcond=None)[0][36 + 13:]; a2, b2 = co[26:39], co[39:52]          # h = 2 cos, sin
    Tg = C.chebvander(xc, 12); return Tg @ (a2 - 1j * b2), len(vals), np.linalg.cond(A)
for wi in (40, 80, 120, 160):
    r = np.flatnonzero(w == wi)
    for hpass in (False, True):
        Wf, n, cond = fitW(V[r], MU[r], X[r], t[r], hpass)
        cc = np.abs(np.vdot(Wf, W2)) / (np.linalg.norm(Wf) * np.linalg.norm(W2))
        print(f"window {wi} {'highpassed' if hpass else 'raw      '}: n {n}, cond {cond:.1e}, fitted |W2| median {np.median(np.abs(Wf)):.1f} vs 16-yr {np.median(np.abs(W2)):.1f}; complex corr with 16-yr W2 {cc:.2f}")
