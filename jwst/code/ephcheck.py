# Check of the transit/eclipse masks used in analyse.py: (1) predictions of published ephemerides at each visit,
# (2) the mid-time actually seen in the Webb white light curve (box + line fit, fixed duration).
import glob, os, ast, numpy as np
H = os.path.expanduser("~/jwst/")
USED = {"AU-Mic": ("b", 2458330.39051, 8.4630004, 3.49), "HD 189733": ("b", 2454279.436714, 2.21857567, 1.80)}
PUB = {"AU-Mic": [("Gilbert+ 2022", 2458330.39080, 8.4630004), ("Szabo+ 2022", 2459041.28272, 8.462995), ("Wittrock+ 2023", 2458330.39168, 8.4630177)],
       "HD 189733": [("ExoClock (Kokori+ 2025)", 2457119.213381, 2.218574947)]}
MARGIN_H = 0.6   # analyse.py masks duration + 1.2 h in total
def near(t0, p, tm, half=False):
    ph = 0.5 if half else 0.0; n = np.round((tm - t0) / p - ph); return t0 + (n + ph) * p
for f in sorted(glob.glob(H + "lc_*.npz")):
    d = np.load(f, allow_pickle=True); t = d["t"] + (2400000.5 if d["t"][0] < 2400000 else 0.0); w = d["wave"]; meta = ast.literal_eval(str(d["meta"])); tg = meta["TARGNAME"]
    key = "AU-Mic" if "AU" in tg.upper() else "HD 189733"; nm, t0, p, dur = USED[key]
    lo, hi = (2.42, 4.00) if meta["FILTER"] == "F322W2" else (3.88, 4.94); m = (w >= lo) & (w <= hi)
    wl = np.nansum(d["flux"][:, m], 1).astype(float); wl /= np.nanmedian(wl)
    nb = int((t[-1] - t[0]) * 720); e = np.linspace(t[0], t[-1], nb + 1); i = np.clip(np.digitize(t, e) - 1, 0, nb - 1)
    tb = np.array([t[i == k].mean() for k in range(nb) if (i == k).sum() > 3]); yb = np.array([np.nanmedian(wl[i == k]) for k in range(nb) if (i == k).sum() > 3])
    tm = 0.5 * (t[0] + t[-1]); best = None
    for kind in ("transit", "eclipse"):
        tu = near(t0, p, tm, kind == "eclipse")
        if not (t[0] + dur / 48 < tu < t[-1] - dur / 48): continue
        for c in np.arange(tu - 2.5 / 24, tu + 2.5 / 24, 0.5 / 1440):
            box = (np.abs(tb - c) < dur / 48).astype(float)
            if box.sum() < 5 or box.sum() > len(tb) - 10: continue
            A = np.c_[np.ones(len(tb)), tb - tm, (tb - tm) ** 2, box]; co, res = np.linalg.lstsq(A, yb, rcond=None)[:2]; chi = ((yb - A @ co) ** 2).sum()
            if best is None or chi < best[0]: best = (chi, c, co[3], kind, tu)
        if best: break
    print("\n%s %s %s start %s" % (tg, os.path.basename(f)[3:-4], meta["FILTER"], meta["DATE-OBS"]))
    if best is None: print("   no transit or eclipse predicted inside the visit"); continue
    chi, c, dep, kind, tu = best
    print("   %s seen in the white light curve: mid BJD %.5f, depth %.3f%% | ephemeris used predicts %.5f | seen minus used %+.1f min | mask margin each side %.0f min" % (kind, c, -100 * dep, tu, (c - tu) * 1440, MARGIN_H * 60))
    for lab, T0, P in PUB[key]:
        tp = near(T0, P, tm, kind == "eclipse"); print("   %-26s predicts %.5f | minus used %+.1f min | seen minus this %+.1f min" % (lab, tp, (tp - tu) * 1440, (c - tp) * 1440))
