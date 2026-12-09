# Wavelength dependence of out-of-transit variability in JWST NIRCam grism time series (AU Mic, HD 189733).
# A description on a handful of visits, not a test. Usage: analyse.py > SPOTCHECK.txt
import os, glob, numpy as np, ast
H = os.path.expanduser("~/jwst/")
EPH = {"AU-Mic": [("b", 2458330.39051 + 64.6 / 1440, 8.4630004, 3.49), ("c", 2458342.2223, 18.85895, 4.50)], "HD 189733": [("b transit", 2454279.436714, 2.21857567, 1.80), ("b eclipse", 2454279.436714 + 2.21857567 / 2, 2.21857567, 1.80)]}
def mad(a): return 1.4826 * np.nanmedian(np.abs(a - np.nanmedian(a)))
def binned(t, y, w):
    k = np.floor((t - t[0]) / w).astype(int); n = k.max() + 1; out = np.full((n,) + y.shape[1:], np.nan); tt = np.full(n, np.nan)
    for i in range(n):
        m = k == i
        if m.sum() >= 5: out[i] = np.nanmedian(y[m], 0); tt[i] = t[m].mean()
    g = np.isfinite(tt); return tt[g], out[g]
def line(x, y):
    A = np.c_[np.ones_like(x), x]; c, *_ = np.linalg.lstsq(A, y, rcond=None); return c
def boot(x, Y, fn, nb=400, block=10, seed=1):
    rng = np.random.default_rng(seed); n = len(x); nbk = max(n // block, 2); out = []
    for _ in range(nb):
        st = rng.integers(0, n - block + 1, nbk); ii = (st[:, None] + np.arange(block)[None, :]).ravel(); out.append(fn(x[ii], Y[ii]))
    return np.std(out, 0)
rows = []
for f in sorted(glob.glob(H + "lc_*.npz")):
    Z = np.load(f, allow_pickle=True); meta = ast.literal_eval(str(Z["meta"])); t = Z["t"]; W = Z["wave"]; F = Z["flux"].astype(float); tg = meta["TARGNAME"]
    if np.nanmedian(t) < 2400000: t = t + 2400000.5
    sm = Z["spec_med"]; use = np.isfinite(sm) & (sm > 0.3 * np.nanmax(sm)) & (np.isfinite(F).mean(0) > 0.99); wl = W[use]; lo, hi = wl.min(), wl.max()
    ed = np.quantile(wl, [0, 1 / 3, 2 / 3, 1]); bands = [use & (W >= ed[i]) & (W <= ed[i + 1]) for i in range(3)]
    L = np.c_[[np.nansum(F[:, b], 1) for b in bands]].T; white = np.nansum(F[:, use], 1)
    tb, Y = binned(t, np.c_[white, L], 2.0 / 1440); Y = Y / np.nanmedian(Y, 0); hrs = (tb - tb[0]) * 24
    print("\n=== %s | %s | %s %s | start %s | %.2f h | integrations %d of %.2f s | useful %.2f-%.2f um | bands %s" % (tg, os.path.basename(f)[3:-4], meta["FILTER"], meta["PUPIL"], meta["DATE-OBS"], hrs[-1], len(t), meta["EFFINTTM"], lo, hi,
          " ".join("%.2f-%.2f" % (ed[i], ed[i + 1]) for i in range(3))))
    intr = np.zeros(len(tb), bool)
    for nm, t0, P, dur in EPH.get(tg, []):
        n = np.round((tb.mean() - t0) / P); mid = t0 + n * P; ins = np.abs(tb - mid) < (dur / 2 + 0.6) / 24; intr |= ins
        print("   predicted %s mid at %.2f h from start (window %.2f h incl. margin): %d of %d bins masked" % (nm, (mid - tb[0]) * 24, dur + 1.2, ins.sum(), len(tb)))
    w = Y[:, 0]; run = np.array([np.nanmedian(w[max(0, i - 15):i + 16]) for i in range(len(w))]); s0 = mad(w - run); fl = (w - run) > 4 * s0
    for i in np.where(fl)[0]: fl[max(0, i - 3):i + 8] = True
    ok = ~intr & ~fl & np.isfinite(Y).all(1); print("   bins %d | in transit/eclipse windows %d | flare-flagged %d | used %d | 2-min scatter of the white light curve %.4f%%" % (len(tb), intr.sum(), (fl & ~intr).sum(), ok.sum(), 100 * s0))
    if ok.sum() < 40: print("   too few bins outside the windows"); continue
    x = hrs[ok] - hrs[ok].mean(); sl = [line(x, Y[ok, j])[1] for j in range(4)]; es = [boot(x, Y[ok, j], lambda a, b: line(a - a.mean(), b)[1]) for j in range(4)]
    print("   linear trend, %% per hour:  white %+.4f +- %.4f | blue %+.4f +- %.4f | middle %+.4f +- %.4f | red %+.4f +- %.4f | total change over the used span: white %+.3f%%" % (
        100 * sl[0], 100 * es[0], 100 * sl[1], 100 * es[1], 100 * sl[2], 100 * es[2], 100 * sl[3], 100 * es[3], 100 * sl[0] * (x.max() - x.min())))
    col = np.log(Y[ok, 1] / Y[ok, 3]); lw = np.log(Y[ok, 0]); cfun = lambda a, b: line(a - a.mean(), b)[1]
    cW = cfun(lw, col); eW = boot(lw, col, cfun); dsl = sl[1] - sl[3]; eds = boot(x, Y[ok, 1] - Y[ok, 3], cfun)
    print("   colour response: d ln(blue/red) / d ln(white) = %+.3f +- %.3f | blue-minus-red trend %+.4f +- %.4f %% per hour | white range used (max-min of 20-min means) %.3f%%" % (cW, eW, 100 * dsl, 100 * eds,
          100 * np.ptp([np.mean(Y[ok, 0][i:i + 10]) for i in range(0, ok.sum() - 10, 10)])))
    rows.append((tg, os.path.basename(f)[3:-4], sl[0], es[0], dsl, eds, cW, eW, float(np.nanmedian(white)), float(tb.mean())))
print("\nSUMMARY (white trend vs blue-minus-red trend, % per hour; spots predict the same sign, with blue-minus-red about +0.07 x white for 4.1 vs 4.8 um)")
for r in rows: print("   %-10s %s  mid BJD %.2f  median white flux %.1f  white %+.4f +- %.4f   blue-red %+.4f +- %.4f   ratio %+.2f   colour response %+.3f +- %.3f" % (r[0], r[1], r[9], r[8], 100 * r[2], 100 * r[3], 100 * r[4], 100 * r[5], r[4] / r[2] if r[2] else np.nan, r[6], r[7]))
for tg in sorted(set(r[0] for r in rows)):
    R = [r for r in rows if r[0] == tg]
    if len(R) >= 3:
        x = np.array([r[2] for r in R]); y = np.array([r[4] for r in R]); ey = np.array([r[5] for r in R]); b = (x * y / ey ** 2).sum() / (x * x / ey ** 2).sum(); eb = 1 / np.sqrt((x * x / ey ** 2).sum())
        lv = np.array([r[8] for r in R]); print("   %s: blue-red trend = (%+.3f +- %.3f) x white trend over %d visits (line through zero; formal error) | visit-to-visit median white flux: %s (range %.2f%%)" % (tg, b, eb, len(R), np.round(lv / lv.mean(), 4), 100 * np.ptp(lv) / lv.mean()))
