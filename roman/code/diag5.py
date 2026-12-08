import os, numpy as np, roman_datamodels as rdm, warnings; warnings.filterwarnings("ignore")
H = os.path.expanduser("~/roman/")
def mad(a): return 1.4826 * np.nanmedian(np.abs(a - np.nanmedian(a)))
for det in ("08", "01"):
    Z = np.load(H + "phot_wfi%s.npz" % det); n = [str(s) for s in Z["names"]]
    same = [(n.index(a), n.index(b)) for a in n for b in n if a[:20] == b[:20] and a[13:20] in ("1003015", "1003021", "1003027") and "_0001_" in a and "_0002_" in b]
    r = 3; area = np.pi * r * r; f = Z["f3"].astype(float); f[Z["ns3"] > 0] = np.nan; raw = f + Z["bkg"] * area; med = np.nanmedian(f, 1)
    mag = -2.5 * np.log10(med * np.median(Z["conv"]) * np.median(Z["pixarea"]) * 1e6 / 3631.0); D = []; NJ = []; M = []; EX = []
    g = np.arange(-1, 2)
    for a, b in same:
        ma = rdm.open(H + "cal/" + n[a]); ja = (np.array(ma.dq) & 4) != 0; mb = rdm.open(H + "cal/" + n[b]); jb = (np.array(mb.dq) & 4) != 0
        ok = np.isfinite(Z["x"][:, a]) & np.isfinite(Z["x"][:, b]); xi = np.rint(Z["x"][ok, a]).astype(int); yi = np.rint(Z["y"][ok, a]).astype(int)
        xb = np.rint(Z["x"][ok, b]).astype(int); yb = np.rint(Z["y"][ok, b]).astype(int)
        nj = ja[yi[:, None, None] + g[None, :, None], xi[:, None, None] + g[None, None, :]].sum((1, 2)) + jb[yb[:, None, None] + g[None, :, None], xb[:, None, None] + g[None, None, :]].sum((1, 2))
        d = (raw[ok, b] - raw[ok, a]) / med[ok]; D.append(d - np.nanmedian(d)); NJ.append(nj); M.append(mag[ok]); EX.append((Z["e3"][ok, a] / f[ok, a]))
    D = np.concatenate(D); NJ = np.concatenate(NJ); M = np.concatenate(M); EX = np.concatenate(EX)
    print("detector", det, "| jump-flagged pixels in the central 3x3 of both exposures (0-18) vs same-pointing scatter of the raw aperture sum")
    print("   AB mag     no flagged pixel: n  scatter%  expected%  ratio |  1-6 flagged: n scatter% ratio |  7+ flagged: n  scatter%  ratio")
    for lo in np.arange(18.0, 22.0, 0.5):
        m = (M >= lo) & (M < lo + 0.5); s = "   %.1f-%.1f " % (lo, lo + 0.5)
        for c in (NJ == 0, (NJ >= 1) & (NJ <= 6), NJ >= 7):
            k = m & c & np.isfinite(D)
            s += "   %5d  %6.2f  %6.2f  %5.2f |" % (k.sum(), 100 * mad(D[k]) / np.sqrt(2), 100 * np.nanmedian(EX[k]), mad(D[k]) / np.sqrt(2) / np.nanmedian(EX[k])) if k.sum() >= 10 else "       -                      |"
        print(s)
