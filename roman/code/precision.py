# Roman WFI bulge time series: photometric precision from repeated aperture photometry of isolated stars.
import os, numpy as np
H = os.path.expanduser("~/roman/")
def mad(a, axis=None): return 1.4826 * np.nanmedian(np.abs(a - np.nanmedian(a, axis=axis, keepdims=True)), axis=axis)
ALL = {}
for det in ("01", "08", "14"):
    Z = np.load(H + "phot_wfi%s.npz" % det); t = Z["t"]; good = (Z["sx"] < 1.6) & (Z["sy"] < 1.6)
    print("\n=== detector WFI%s | exposures %d | sharp %d | trailed %d (star width > 1.6 px)" % (det, len(t), good.sum(), (~good).sum()))
    days = sorted(set(np.floor(t[good] + 0.5).astype(int))); print("   sharp exposures: MJD %.4f to %.4f, span %.1f h | median spacing %.1f min | pointing drift (median star shift vs WCS, px): x %.2f..%.2f y %.2f..%.2f" % (
        t[good].min(), t[good].max(), (t[good].max() - t[good].min()) * 24, np.median(np.diff(t[good])) * 1440, Z["dxy"][good, 0].min(), Z["dxy"][good, 0].max(), Z["dxy"][good, 1].min(), Z["dxy"][good, 1].max()))
    xs = Z["x"][:, good]; print("   star position range over the sharp exposures (px, median over stars): x %.1f y %.1f" % (np.nanmedian(np.nanmax(xs, 1) - np.nanmin(xs, 1)), np.nanmedian(np.nanmax(Z["y"][:, good], 1) - np.nanmin(Z["y"][:, good], 1))))
    for r in (2, 3, 4):
        f = Z["f%d" % r][:, good].astype(float); e = Z["e%d" % r][:, good].astype(float); ns = Z["ns%d" % r][:, good]; tt = t[good]; E = f.shape[1]
        f[ns > 0] = np.nan; nok = np.isfinite(f).sum(1); keep = (nok >= 0.8 * E) & (np.nanmedian(f, 1) > 0); f = f[keep]; e = e[keep]
        med = np.nanmedian(f, 1); jy = med * np.median(Z["conv"]) * np.median(Z["pixarea"]) * 1e6; mag = -2.5 * np.log10(jy / 3631.0)
        rel = f / med[:, None]; bright = med > np.nanpercentile(med, 60); zp = np.nanmedian(rel[bright], 0)
        for _ in range(2):
            rel = f / zp[None, :]; rel = rel / np.nanmedian(rel, 1)[:, None]; zp = zp * np.nanmedian(rel[bright], 0)
        rel = f / zp[None, :]; rel = rel / np.nanmedian(rel, 1)[:, None]
        rms = mad(rel, axis=1); sd = np.nanstd(rel, 1); exp = np.nanmedian(e / f, 1)
        dt = np.diff(tt) * 1440; pr = np.where(dt < 3.0)[0]; pd = (rel[:, pr + 1] - rel[:, pr]) / np.sqrt(2)
        if r == 3:
            print("   exposure zero points (relative throughput): min %.4f max %.4f scatter %.4f | consecutive pairs (< 3 min apart): %d" % (zp.min(), zp.max(), mad(zp), len(pr)))
        print("   aperture radius %d px (%.2f arcsec): stars %d" % (r, r * 0.11, keep.sum()))
        print("      AB mag    stars  flux DN/s  scatter%%  std%%   pair%%   expected%%  scatter/expected")
        rows = []
        for lo in np.arange(15.0, 24.0, 0.5):
            m = (mag >= lo) & (mag < lo + 0.5)
            if m.sum() < 8: continue
            pp = mad(pd[m].ravel()); rows.append((lo, m.sum(), np.median(med[m]), 100 * np.median(rms[m]), 100 * np.median(sd[m]), 100 * pp, 100 * np.median(exp[m]), np.median(rms[m]) / np.median(exp[m])))
            print("      %.1f-%.1f %6d  %9.0f  %7.2f  %6.2f  %6.2f  %8.2f   %6.2f" % ((lo, lo + 0.5) + rows[-1][1:]))
        ALL[(det, r)] = rows
        if r == 3:
            b = (mag < np.nanpercentile(mag, 10)); print("      brightest 10%% of stars (AB < %.2f): median scatter %.3f%%, pair %.3f%%, expected %.3f%%" % (np.nanpercentile(mag, 10), 100 * np.median(rms[b]), 100 * mad(pd[b].ravel()), 100 * np.median(exp[b])))
            # scatter of 4-exposure and whole-night means for the brightest stars: does it average down?
            d2 = np.floor(tt + 0.5); 
            sel = rel[b]; k = E // 5 * 5; bn = np.nanmean(sel[:, :k].reshape(len(sel), -1, 5), 2); print("      brightest 10%%: scatter of 5-exposure means %.3f%% (white noise would give %.3f%%)" % (100 * np.median(mad(bn, axis=1)), 100 * np.median(rms[b]) / np.sqrt(5)))
            # dependence on sub-pixel position: correlation of rel with pixel phase for bright stars
            x = Z["x"][:, good][keep][b]; y = Z["y"][:, good][keep][b]; ph = np.hypot(x - np.rint(x), y - np.rint(y)); rr = (sel - 1).ravel(); ok = np.isfinite(rr) & np.isfinite(ph.ravel())
            lo_ = rr[ok][ph.ravel()[ok] < 0.2]; hi_ = rr[ok][ph.ravel()[ok] > 0.5]
            print("      brightest 10%%: mean relative flux when the star is centred on a pixel (< 0.2 px) %+.3f%% (n %d), near a pixel corner (> 0.5 px) %+.3f%% (n %d)" % (100 * np.mean(lo_), len(lo_), 100 * np.mean(hi_), len(hi_)))
np.save(H + "precision_rows.npy", np.array([(int(d), r) + tuple(x) for (d, r), rows in ALL.items() for x in rows]))
