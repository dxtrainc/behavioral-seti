#!/usr/bin/env python3
"""D6b correction R (D6b_PREREG.txt, THE CORRECTION): remove HMI's detector-fixed daily velocity error from the raw cell series.
Per latitude row and fixed 27-day window (starts 2010-01-01 00:00 + 27 m days; tied to no tested clock), least squares over every
cell value in the row with mu > 0.3:
    v_jt = c_j + sum_{p=0..12} d_p T_p(x) + sum_{h=1..4} sum_{p=0..12} T_p(x) [a_hp cos(2 pi h t) + b_hp sin(2 pi h t)]
t = days since 2010-01-01 from T_OBS (the D6 series' own time), x = CMD / 75 deg clipped to [-1, 1] (CMD of the cell centre),
T_p Chebyshev. The corrected value = v minus the fitted h = 1..4 terms only, applied to every finite value in the window
(any mu). Row-windows with < 2,000 fitted values become gaps (NaN).
Usage: d6b_correct.py SRC.npz OUT.npz   (writes the corrected cell array; everything else copied unchanged)"""
import sys, numpy as np
from numpy.polynomial import chebyshev as C
P, H, WIN, MUFIT, NMIN, XSCALE = 12, 4, 27.0, 0.3, 2000, 75.0
def design_daily(x, t):
    """the h = 1..4 x Chebyshev(0..12) columns (cos, sin)"""
    Tp = C.chebvander(x, P)                                                          # (n, 13)
    cols = []
    for h in range(1, H + 1):
        c, s = np.cos(2 * np.pi * h * t), np.sin(2 * np.pi * h * t); cols += [Tp * c[:, None], Tp * s[:, None]]
    return Tp, np.concatenate(cols, 1)
def correct_row(V, MUr, crln, t, nlon):
    """V, MUr: (T, nlon) raw velocities and mu of one row. Returns the corrected (T, nlon) array and the number of row-windows fitted / gapped."""
    out = np.full(V.shape, np.nan); cmd = (((360.0 / nlon) * (np.arange(nlon)[None, :] + 0.5) - crln[:, None] + 180.0) % 360.0) - 180.0
    X = np.clip(cmd / XSCALE, -1, 1); w = np.floor(t / WIN).astype(np.int64); nfit = ngap = 0
    for wi in np.unique(w):
        r = np.flatnonzero(w == wi); v, m, x = V[r], MUr[r], X[r]
        fin = np.isfinite(v) & np.isfinite(m); fit = fin & (m > MUFIT)
        if fit.sum() < NMIN: ngap += 1; continue
        ti, ji = np.nonzero(fit); tt = t[r][ti]; xx = x[ti, ji]
        Tp, D = design_daily(xx, tt); A = np.concatenate([np.eye(nlon)[ji], Tp, D], 1)
        coef = np.linalg.lstsq(A, v[ti, ji], rcond=None)[0]; cd = coef[nlon + P + 1:]
        ta, ja = np.nonzero(fin); _, Da = design_daily(x[ta, ja], t[r][ta]); o = np.full(v.shape, np.nan)
        o[ta, ja] = v[ta, ja] - Da @ cd; out[r] = o; nfit += 1
    return out, nfit, ngap
if __name__ == "__main__":
    Z = dict(np.load(sys.argv[1], allow_pickle=True)); t = Z["tobs"]; cell = Z["cell"].astype(np.float64); mu = Z["mu"]
    new = np.empty(cell.shape, np.float32)
    for i in range(cell.shape[1]):
        new[:, i, :], nf, ng = correct_row(cell[:, i, :], mu[:, i, :], Z["crln"], t, cell.shape[2])
        print(f"row {i}: {nf} windows fitted, {ng} gapped", flush=True)
    Z["cell"] = new; np.savez(sys.argv[2], **Z); print("wrote", sys.argv[2])
