import os, numpy as np, warnings; warnings.filterwarnings("ignore")
H = os.path.expanduser("~/roman/")
def mad(a): return 1.4826 * np.nanmedian(np.abs(a - np.nanmedian(a)))
for det in ("08", "01"):
    Z = np.load(H + "phot_wfi%s.npz" % det); n = [str(s) for s in Z["names"]]
    same = [(n.index(a), n.index(b)) for a in n for b in n if a[:20] == b[:20] and a[13:20] in ("1003015", "1003021", "1003027") and "_0001_" in a and "_0002_" in b]
    bk = Z["bkg"].astype(float); print("detector", det, "| background (annulus median) pair difference, robust sigma: %.3f DN/s per pixel | typical annulus scatter %.1f" % (mad(np.concatenate([bk[:, b] - bk[:, a] for a, b in same])) / np.sqrt(2), np.nanmedian(Z["bstd"])))
    for r in (2, 3):
        area = np.pi * r * r; f = Z["f%d" % r].astype(float); e = Z["e%d" % r].astype(float); f[Z["ns%d" % r] > 0] = np.nan; raw = f + bk * area
        med = np.nanmedian(f, 1); mag = -2.5 * np.log10(med * np.median(Z["conv"]) * np.median(Z["pixarea"]) * 1e6 / 3631.0)
        print("   radius %d px:  AB mag   stars   with own background %%   raw aperture sum %%   expected %%   raw/expected" % r)
        for lo in np.arange(17.5, 22.5, 0.5):
            m = (mag >= lo) & (mag < lo + 0.5)
            if m.sum() < 15: continue
            def ps(q):
                out = []
                for a, b in same:
                    d = (q[m, b] - q[m, a]) / med[m]; out.append(d - np.nanmedian(d))
                return mad(np.concatenate(out)) / np.sqrt(2)
            ex = np.nanmedian(e[m] / f[m]); print("              %.1f-%.1f %6d        %6.2f                %6.2f            %6.2f       %5.2f" % (lo, lo + 0.5, m.sum(), 100 * ps(f), 100 * ps(raw), 100 * ex, ps(raw) / ex))
