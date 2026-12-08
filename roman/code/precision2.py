# Scatter of the second-pass photometry. Usage: precision2.py <detector> <recal|cal> [...]
import os, sys, numpy as np, warnings; warnings.filterwarnings("ignore")
H = os.path.expanduser("~/roman/")
def mad(a, axis=None): return 1.4826 * np.nanmedian(np.abs(a - np.nanmedian(a, axis=axis, keepdims=True)), axis=axis)
for det, src in zip(sys.argv[1::2], sys.argv[2::2]):
    Z = np.load(H + "phot2_%s_wfi%s.npz" % (src, det)); n = [str(s) for s in Z["names"]]; t = Z["t"]; E = len(n)
    same = [(n.index(a), n.index(b)) for a in n for b in n if a[:20] == b[:20] and a[13:20] in ("1003015", "1003021", "1003027") and "_0001_" in a and "_0002_" in b]
    print("\n=== detector WFI%s | %s | sharp exposures %d | same-pointing pairs %d" % (det, "REPROCESSED, jump detection off" if src == "recal" else "ARCHIVE level 2", E, len(same)))
    ref = Z["ap3"]; medr = np.nanmedian(ref, 1); mag = -2.5 * np.log10(medr * float(Z["conv"]) * float(Z["pixarea"]) * 1e6 / 3631.0)
    res = {}
    for lab, f, e in (("aperture 2 px", Z["ap2"], Z["ape2"]), ("aperture 3 px", Z["ap3"], Z["ape3"]), ("PSF fit", Z["psf"], Z["psfe"])):
        f = f.astype(float).copy(); keep = (np.isfinite(f).sum(1) >= 0.8 * E) & (np.nanmedian(f, 1) > 0) & np.isfinite(mag); med = np.nanmedian(f, 1)
        bright = keep & (med > np.nanpercentile(med[keep], 60)); rel = f / med[:, None]; zp = np.nanmedian(rel[bright], 0)
        for _ in range(3):
            rel = f / zp[None, :]; rel = rel / np.nanmedian(rel, 1)[:, None]; zp = zp * np.nanmedian(rel[bright], 0)
        rel = f / zp[None, :]; rel = rel / np.nanmedian(rel, 1)[:, None]; rel[~keep] = np.nan
        res[lab] = (rel, mad(rel, axis=1), np.nanmedian(e / f, 1), keep)
    print("   AB mag     stars |  all sharp exposures, scatter %% (expected %%)                         |  same pointing only, scatter %% ")
    print("                    |  aperture 2 px      aperture 3 px      PSF fit          |  ap 2 px   ap 3 px   PSF fit")
    for lo in np.arange(17.5, 23.0, 0.5):
        m = (mag >= lo) & (mag < lo + 0.5) & res["aperture 3 px"][3]
        if m.sum() < 15: continue
        s = "   %.1f-%.1f %6d | " % (lo, lo + 0.5, m.sum()); s2 = ""
        for lab in ("aperture 2 px", "aperture 3 px", "PSF fit"):
            rel, rms, ex, keep = res[lab]; mm = m & keep; s += " %6.2f (%5.2f)    " % (100 * np.nanmedian(rms[mm]), 100 * np.nanmedian(ex[mm]))
            d = np.concatenate([(rel[mm, b] - rel[mm, a]) - np.nanmedian(rel[mm, b] - rel[mm, a]) for a, b in same]) if same else np.array([np.nan]); s2 += "  %6.2f  " % (100 * mad(d) / np.sqrt(2))
        print(s + "|" + s2)
    rel, rms, ex, keep = res["PSF fit"]; b = keep & (mag < 19.5); k = E // 5 * 5
    if b.sum() > 10:
        bn = np.nanmean(rel[b][:, :k].reshape(b.sum(), -1, 5), 2); print("   PSF fit, stars brighter than AB 19.5: single-exposure scatter %.2f%% | scatter of 5-exposure means %.2f%% (white noise: %.2f%%)" % (100 * np.nanmedian(rms[b]), 100 * np.nanmedian(mad(bn, axis=1)), 100 * np.nanmedian(rms[b]) / np.sqrt(5)))
