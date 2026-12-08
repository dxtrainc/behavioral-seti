# Roman bulge time series, second pass: aperture and empirical-PSF photometry on the sharp exposures.
# Usage: phot2.py <detector> <recal|cal>    recal = reprocessed without jump detection, cal = archive level 2
# Star list and per-exposure positions come from phot_wfi<det>.npz (measured on the archive images; same pixel grid).
import sys, os, numpy as np, warnings
import roman_datamodels as rdm
from scipy.interpolate import RectBivariateSpline
from scipy import ndimage
from photutils.aperture import CircularAperture, CircularAnnulus, aperture_photometry, ApertureStats
from astropy.stats import SigmaClip
warnings.filterwarnings("ignore")
DET, SRC = sys.argv[1], sys.argv[2]; H = os.path.expanduser("~/roman/")
Z = np.load(H + "phot_wfi%s.npz" % DET); names = [str(s) for s in Z["names"]]
sharp = [j for j in range(len(names)) if Z["sx"][j] < 1.6 and Z["sy"][j] < 1.6 and names[j].startswith("r01054020")]
path = (lambda n: H + "recal/" + n.replace("_cal.asdf", "_nojump_cal.asdf")) if SRC == "recal" else (lambda n: H + "cal/" + n)
sharp = [j for j in sharp if os.path.exists(path(names[j]))]; E = len(sharp); N = len(Z["ra"]); HB = 5; g = np.arange(-HB, HB + 1); S = 2 * HB + 1
print("detector", DET, "source", SRC, "sharp exposures", E, "stars", N, flush=True)
X = Z["x"][:, sharp].astype(float); Y = Z["y"][:, sharp].astype(float); T = Z["t"][sharp]
CUT = np.full((N, E, S, S), np.nan, np.float32); ERR = np.full((N, E, S, S), np.nan, np.float32); SAT = np.zeros((N, E), bool)
AP = {r: np.full((N, E), np.nan) for r in (2, 3)}; APE = {r: np.full((N, E), np.nan) for r in (2, 3)}; BK = np.full((N, E), np.nan); NJ = np.zeros((N, E), np.int16)
for k, j in enumerate(sharp):
    m = rdm.open(path(names[j])); d = np.array(m.data, dtype=np.float32); e = np.array(m.err, dtype=np.float32); dq = np.array(m.dq)
    bad = ~np.isfinite(d) | ((dq & 1) != 0) | ~np.isfinite(e) | (e <= 0); sat = (dq & 2) != 0; jmp = (dq & 4) != 0
    ok = np.isfinite(X[:, k]) & (X[:, k] > 20) & (X[:, k] < 4068) & (Y[:, k] > 20) & (Y[:, k] < 4068); ii = np.where(ok)[0]; pos = np.c_[X[ii, k], Y[ii, k]]
    st = ApertureStats(d, CircularAnnulus(pos, 8.0, 14.0), mask=bad, sigma_clip=SigmaClip(3.0, maxiters=5)); BK[ii, k] = np.asarray(st.median)
    d0 = np.where(bad, 0.0, d); v0 = np.where(bad, 0.0, e.astype(np.float64) ** 2)
    for r in (2, 3):
        ap = CircularAperture(pos, float(r)); s = np.asarray(aperture_photometry(d0, ap, method="exact")["aperture_sum"]); nb = np.asarray(aperture_photometry(bad.astype(float), ap, method="center")["aperture_sum"])
        ns = np.asarray(aperture_photometry(sat.astype(float), ap, method="center")["aperture_sum"])
        AP[r][ii, k] = np.where((nb > 0) | (ns > 0), np.nan, s); APE[r][ii, k] = np.sqrt(np.asarray(aperture_photometry(v0, ap, method="exact")["aperture_sum"]))
    xi = np.rint(X[ii, k]).astype(int); yi = np.rint(Y[ii, k]).astype(int); sl = (yi[:, None, None] + g[None, :, None], xi[:, None, None] + g[None, None, :])
    c = d[sl]; c[bad[sl]] = np.nan; CUT[ii, k] = c; ERR[ii, k] = e[sl]; SAT[ii, k] = sat[sl][:, HB - 2:HB + 3, HB - 2:HB + 3].any((1, 2)); NJ[ii, k] = jmp[sl][:, HB - 1:HB + 2, HB - 1:HB + 3].sum((1, 2))
    print(k, names[j][:26], "stars", len(ii), "jump-flagged pixel fraction in star cores %.2f" % (jmp[sl][:, HB - 1:HB + 2, HB - 1:HB + 2].mean()), flush=True)
# static background: the sky under a star is fixed; only a global level changes from exposure to exposure
gl = np.nanmedian(BK, 0); bs = np.nanmedian(BK - gl[None, :], 1); BG = bs[:, None] + gl[None, :]
for r in (2, 3):
    AP[r] = AP[r] - BG * np.pi * r * r
# ---------- empirical PSF, 4x oversampled, one per detector ----------
OS = 4; R = 4.0; nodes = np.arange(-R, R + 1e-9, 1.0 / OS); nn = len(nodes)
xc = X - np.rint(X); yc = Y - np.rint(Y)                      # star centre relative to the central pixel of the cut-out
F = AP[3].copy() / 0.9; medf = np.nanmedian(F, 1); bright = np.isfinite(medf) & (medf > np.nanpercentile(medf, 60)) & ~SAT.any(1)
D = CUT - BG[:, :, None, None]; W = 1.0 / ERR.astype(np.float64) ** 2; W[~np.isfinite(D) | ~np.isfinite(W)] = 0.0; D = np.nan_to_num(D)
gy, gx = np.meshgrid(g, g, indexing="ij")
def build(F, xc, yc):
    u = gx[None, None] - xc[bright][:, :, None, None]; v = gy[None, None] - yc[bright][:, :, None, None]; val = D[bright] / F[bright][:, :, None, None]
    ok = (W[bright] > 0) & np.isfinite(val) & (np.abs(u) <= R + 0.124) & (np.abs(v) <= R + 0.124) & np.isfinite(u)
    iu = np.rint((u[ok] + R) * OS).astype(int); iv = np.rint((v[ok] + R) * OS).astype(int); vv = val[ok]; P = np.zeros((nn, nn))
    idx = iv * nn + iu; o = np.argsort(idx); idx = idx[o]; vv = vv[o]; st = np.searchsorted(idx, np.arange(nn * nn)); en = np.searchsorted(idx, np.arange(nn * nn), side="right")
    for q in range(nn * nn):
        if en[q] - st[q] >= 5:
            P.flat[q] = np.median(vv[st[q]:en[q]])
    P = ndimage.gaussian_filter(P, 0.5); P = np.clip(P, 0, None); P /= P.sum() / OS ** 2                       # integral over pixels = 1
    return RectBivariateSpline(nodes, nodes, P, kx=3, ky=3), P
def fit(spl, F, xc, yc, half=3, it=4, move=True):
    s = slice(HB - half, HB + half + 1); d = D[:, :, s, s]; w = W[:, :, s, s]; ux = gx[s, s][None, None]; uy = gy[s, s][None, None]
    for _ in range(it):
        u = ux - xc[:, :, None, None]; v = uy - yc[:, :, None, None]; uu = np.clip(np.nan_to_num(u), -R, R); vv = np.clip(np.nan_to_num(v), -R, R)
        p = spl.ev(vv, uu); F = (w * p * d).sum((2, 3)) / (w * p * p).sum((2, 3))
        if move:
            px = -spl.ev(vv, uu, dy=1); py = -spl.ev(vv, uu, dx=1); res = d - F[:, :, None, None] * p
            a11 = (w * px * px).sum((2, 3)); a22 = (w * py * py).sum((2, 3)); a12 = (w * px * py).sum((2, 3)); b1 = (w * px * res).sum((2, 3)); b2 = (w * py * res).sum((2, 3))
            det = a11 * a22 - a12 ** 2; dx = (a22 * b1 - a12 * b2) / det / F; dy = (a11 * b2 - a12 * b1) / det / F
            xc = xc + np.clip(np.nan_to_num(dx), -0.3, 0.3); yc = yc + np.clip(np.nan_to_num(dy), -0.3, 0.3)
    u = ux - xc[:, :, None, None]; v = uy - yc[:, :, None, None]; p = spl.ev(np.clip(np.nan_to_num(v), -R, R), np.clip(np.nan_to_num(u), -R, R))
    den = (w * p * p).sum((2, 3)); F = (w * p * d).sum((2, 3)) / den; chi = (w * (d - F[:, :, None, None] * p) ** 2).sum((2, 3)) / np.maximum((w > 0).sum((2, 3)) - 3, 1)
    nbad = (w[:, :, half - 1:half + 2, half - 1:half + 2] == 0).sum((2, 3))
    return np.where((nbad > 0) | ~np.isfinite(xc), np.nan, F), 1 / np.sqrt(den), xc, yc, chi
for rnd in range(4):
    spl, P = build(F, xc, yc); F, FE, xc, yc, chi = fit(spl, F, xc, yc)
    print("PSF round", rnd, "| peak value at centre (fraction of flux in a pixel centred on the star) %.3f | flux inside r=3 px %.3f | median reduced chi2 of bright stars %.2f" % (
        spl.ev(0, 0), P[np.hypot(*np.meshgrid(nodes, nodes)) <= 3].sum() / OS ** 2, np.nanmedian(chi[bright])), flush=True)
F[SAT] = np.nan
np.savez(H + "phot2_%s_wfi%s.npz" % (SRC, DET), t=T, names=np.array([names[j] for j in sharp]), ap2=AP[2], ap3=AP[3], ape2=APE[2], ape3=APE[3], psf=F, psfe=FE, chi=chi, xc=xc + np.rint(X), yc=yc + np.rint(Y), bk=BK, nj=NJ,
         epsf=P, conv=np.median(Z["conv"]), pixarea=np.median(Z["pixarea"]), ra=Z["ra"], dec=Z["dec"])
print("PHOT2 DONE", DET, SRC)
