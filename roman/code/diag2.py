import os, numpy as np, warnings; warnings.filterwarnings("ignore")
H = os.path.expanduser("~/roman/")
def mad(a): return 1.4826 * np.nanmedian(np.abs(a - np.nanmedian(a)))
for det in ("01", "08", "14"):
    Z = np.load(H + "phot_wfi%s.npz" % det); n = [str(s) for s in Z["names"]]
    same = [(n.index(a), n.index(b)) for a in n for b in n if a[:20] == b[:20] and a[13:20] in ("1003015", "1003021", "1003027") and "_0001_" in a and "_0002_" in b]
    dith = [(i, i + 1) for i in range(len(n) - 1) if n[i][13:17] == "1002" and n[i][:20] == n[i + 1][:20]]
    print("detector", det, "| zero-shift pairs", len(same), "| half-pixel dither pairs", len(dith))
    for r in (2, 3):
        f = Z["f%d" % r].astype(float); e = Z["e%d" % r].astype(float); f[Z["ns%d" % r] > 0] = np.nan
        med = np.nanmedian(f, 1); mag = -2.5 * np.log10(med * np.median(Z["conv"]) * np.median(Z["pixarea"]) * 1e6 / 3631.0)
        print("   radius %d px:  AB mag   stars   same-pointing pair %%   dithered pair %%   expected %%   same/expected" % r)
        for lo in np.arange(17.5, 22.5, 0.5):
            m = (mag >= lo) & (mag < lo + 0.5)
            if m.sum() < 15: continue
            def ps(pairs):
                out = []
                for a, b in pairs:
                    d = (f[m, b] - f[m, a]) / med[m]; d = d - np.nanmedian(d); out.append(d)
                return mad(np.concatenate(out)) / np.sqrt(2)
            ex = np.nanmedian(e[m] / f[m])
            print("              %.1f-%.1f %6d      %6.2f              %6.2f           %6.2f        %5.2f" % (lo, lo + 0.5, m.sum(), 100 * ps(same), 100 * ps(dith), 100 * ex, ps(same) / ex))
