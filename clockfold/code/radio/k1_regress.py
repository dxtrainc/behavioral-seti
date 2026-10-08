#!/usr/bin/env python3
"""T2 activity regression (K1_STRUCTURE_PREREG.txt, item omitted from the first k1_structure.py run; added 2026-09-27).
Per Carrington rotation (NoRP 9.4 GHz, same data, cleaning and clock as k1_structure.py): carrier z_j, its error s_j,
and the rotation's mean flux S_j (SFU, from the uncleaned 10-s bins). Projection on the mean carrier phase:
  p_j = Re(z_j exp(-i theta)),  theta = arg(sum z_j / s_j^2)
Weighted least squares (weights 1/s_j^2):
  (a) fractional:  p_j = a + b (S_j - <S>)                  dilution predicts b < 0
  (b) absolute:    p_j S_j = a' + b' (S_j - <S>)  [SFU]     a constant oscillation predicts b' = 0
Usage: k1_regress.py RED_DIR"""
import sys, math, numpy as np
RD = sys.argv[1]
sys.argv = ["fold_norp_pmode.py", RD, "8"]
import fold_norp_pmode as F
from k1_structure import clean, rot_phase
def wls(x, y, w):
    X = np.column_stack([np.ones_like(x), x]); W = np.diag(w) if len(x) < 2000 else None
    A = (X * w[:, None]).T @ X; b = np.linalg.solve(A, (X * w[:, None]).T @ y); cov = np.linalg.inv(A)
    r = y - X @ b; chi = float((w * r**2).sum()); return b, np.sqrt(np.diag(cov)), chi, len(x) - 2
if __name__ == "__main__":
    import warnings; warnings.filterwarnings("ignore")
    tg, phm, gapm = F.golf_full("MEAN"); _, _, gap1 = F.golf_full("PM1"); _, _, gap2 = F.golf_full("PM2")
    gap = gapm | gap1 | gap2; U = np.exp(-2j * np.pi * phm).astype(np.complex64)
    t, L = F.load_norp(); x = L[:, 3]
    g = np.isfinite(x) & (t > tg[0]) & (t < tg[-1]); t, x = t[g], x[g]
    i0 = np.round((t - tg[0]) * 86400 / F.DTG).astype(np.int64); ok = ~gap[i0]; t, x = t[ok], x[ok]
    rot_all = np.floor(rot_phase(t)["carr"]).astype(np.int64)
    tt, y = clean(t, x); i1 = np.round((tt - tg[0]) * 86400 / F.DTG).astype(np.int64)
    rot = np.floor(rot_phase(tt)["carr"]).astype(np.int64)
    Z, S, FL = [], [], []
    for r_ in np.unique(rot):
        m = rot == r_
        if m.sum() < 20000: continue
        yy = y[m]; Z.append(2 * np.mean(yy * U[i1[m]])); S.append(np.std(yy) * math.sqrt(2 / m.sum()))
        FL.append(float(np.exp(np.median(x[rot_all == r_]))))
    Z, S, FL = np.array(Z), np.array(S), np.array(FL); w = 1 / S**2
    th = np.angle((w * Z).sum()); p = (Z * np.exp(-1j * th)).real; xc = FL - np.average(FL, weights=w)
    print(f"{len(Z)} rotations; mean carrier phase {math.degrees(th)%360:.0f} deg; 9.4 GHz flux {FL.min():.0f}-{FL.max():.0f} SFU (median {np.median(FL):.0f})")
    b, e, chi, dof = wls(xc, p, w)
    print(f"(a) fractional: a = {b[0]:.2e} +- {e[0]:.1e};  slope b = {b[1]:.2e} +- {e[1]:.1e} per SFU ({b[1]/e[1]:+.1f} sigma); chi2 {chi:.0f}/{dof}")
    b2, e2, chi2_, dof2 = wls(xc, p * FL, w / FL**2)
    print(f"(b) absolute:   a' = {b2[0]:.2e} +- {e2[0]:.1e} SFU;  slope b' = {b2[1]:.2e} +- {e2[1]:.1e} ({b2[1]/e2[1]:+.1f} sigma); chi2 {chi2_:.0f}/{dof2}")
    for lo, hi in ((0, 33.3), (33.3, 66.7), (66.7, 100)):
        q1, q2 = np.percentile(FL, [lo, hi]); m = (FL >= q1) & (FL <= q2); ww = w[m]
        pm = (ww * p[m]).sum() / ww.sum(); pe = 1 / math.sqrt(ww.sum()); fm = np.average(FL[m], weights=ww)
        print(f"   flux {q1:.0f}-{q2:.0f} SFU: fractional {pm:.2e} +- {pe:.1e} ({pm/pe:.1f} sigma); absolute {pm*fm*1e3:.2f} +- {pe*fm*1e3:.2f} mSFU")
