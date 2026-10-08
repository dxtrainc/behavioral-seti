#!/usr/bin/env python3
"""Independent test of the NoRP k = 1 trace (2026-09-27): RSTN whole-Sun flux folded on the GOLF p-mode phase.
NoRP 9.4 GHz: p = 1.7e-4, fractional amplitude 1.3e-5, phase 129 deg (halves 134/123 deg), strongest at low activity.
Pre-stated test: RSTN 8800 and 4995 MHz; a solar signal should appear with a comparable amplitude and a similar phase
(ground sites and Nobeyama see the Sun within seconds of each other: < 10 deg at 311 s). 2695 and 15400 MHz reported too.
Data: red/rstn_<site>_<year>.npz (1-s log flux + excursion flags), 1996-2022, averaged to 10-s bins (>= 5 s) per site.
Cleaning per site: 0.25-d running-mean detrend; drop residuals beyond 5x the robust spread of their 27-d window; redo.
Reported per frequency: all sites; each site; halves; activity terciles (days ranked by that site's own daily mean);
the expected 1-sigma amplitude error sigma_A = rms * sqrt(2/N) (N bins, white-noise approximation, so a null can be
judged against the NoRP amplitude); the 40 wrong clocks at k = 1.
Usage: check_rstn_k1.py RED_DIR"""
import sys, os, glob, math, numpy as np
RD = sys.argv[1]
sys.argv = ["fold_norp_pmode.py", RD, "8"]
import fold_norp_pmode as F
SITES = ["learmonth", "palehua", "sagamore-hill", "san-vito"]; QS = {4: 2695, 5: 4995, 6: 8800, 7: 15400}
def amp(y, ph):
    z = np.mean(y * np.exp(-2j * np.pi * ph)); return 2 * abs(z), math.degrees(np.angle(z)) % 360
def bins10(site):
    T, V = [], {q: [] for q in QS}
    for f in sorted(glob.glob(os.path.join(RD, f"rstn_{site}_*.npz"))):
        y = int(f[-8:-4])
        if y < 1996 or y > 2022: continue
        z = np.load(f); t = z["t"]; Lf = z["logF"]; Fl = z["flag"]
        b = np.floor(t * F.NB).astype(np.int64); u, inv = np.unique(b, return_inverse=True); T.append((u + 0.5) / F.NB)
        for q in QS:
            x = np.where(Fl[:, q], np.nan, Lf[:, q]).astype(float); g = np.isfinite(x)
            c = np.bincount(inv[g], minlength=len(u)); s = np.bincount(inv[g], weights=x[g], minlength=len(u))
            V[q].append(np.where(c >= 5, s / np.maximum(c, 1), np.nan))
    return np.concatenate(T), {q: np.concatenate(v) for q, v in V.items()}
if __name__ == "__main__":
    import warnings; warnings.filterwarnings("ignore")
    tg, phm, gapm = F.golf_full("MEAN"); _, _, gap1 = F.golf_full("PM1"); _, _, gap2 = F.golf_full("PM2")
    half = -365
    data = {q: [] for q in QS}                                   # per q: list of (t, y, ph, site, act)
    for si, site in enumerate(SITES):
        t, V = bins10(site); inr = (t > tg[0]) & (t < tg[-1]); t = t[inr]
        idx = np.clip(np.round((t - tg[0]) * 86400 / F.DTG).astype(np.int64), 0, len(tg) - 1)
        okc = ~(gapm[idx] | gap1[idx] | gap2[idx]); PH = np.interp(t, tg, phm)
        for q in QS:
            x_all = V[q][inr]; g = okc & np.isfinite(x_all); tt = t[g]; x = x_all[g]
            if len(tt) < 1e5: continue
            yv = x - F.runmean(tt, x, 0.25)
            wi = np.floor(tt / 27.0).astype(np.int64); keep = np.ones(len(yv), bool)
            for w_ in np.unique(wi):
                m_ = wi == w_; r_ = yv[m_]; sg = 1.4826 * np.median(np.abs(r_ - np.median(r_))); keep[m_] = np.abs(r_) <= 5 * max(sg, 1e-12)
            tt, x = tt[keep], x[keep]; y = x - F.runmean(tt, x, 0.25); ph = PH[g][keep]
            day = np.floor(tt).astype(np.int64); u, inv = np.unique(day, return_inverse=True)
            dm = np.bincount(inv, weights=x) / np.bincount(inv); a = dm[inv]
            q1, q2 = np.percentile(dm, [33.3, 66.7]); act = np.where(a < q1, 0, np.where(a < q2, 1, 2))
            data[q].append((tt, y, ph, np.full(len(tt), si), act))
        print(f"  {site}: loaded", flush=True)
    for q, fq in QS.items():
        if not data[q]: continue
        tt, y, ph, s, act = (np.concatenate([d[i] for d in data[q]]) for i in range(5))
        sA = np.std(y) * math.sqrt(2 / len(y))
        r = F.fold(y, ph, [1]); A, phs = amp(y, ph)
        print(f"== {fq} MHz: {len(y)} bins; expected amplitude error sigma_A {sA:.1e} (NoRP 9.4 GHz amplitude 1.3e-5 = {1.3e-5/sA:.1f} sigma_A)")
        print(f"   {'all sites':16s} p(k=1) {r[0][2]:.1e}  amplitude {A:.2e}  phase {phs:5.0f} deg", flush=True)
        subsets = {**{SITES[i]: s == i for i in range(4)}, "1996-2008": tt < half, "2009-2022": tt >= half,
                   "low activity": act == 0, "mid activity": act == 1, "high activity": act == 2}
        for name, m in subsets.items():
            if m.sum() < 1e5: continue
            rr = F.fold(y[m], ph[m], [1]); A_, p_ = amp(y[m], ph[m])
            print(f"   {name:16s} p(k=1) {rr[0][2]:.1e}  amplitude {A_:.2e}  phase {p_:5.0f} deg  (sigma_A {np.std(y[m])*math.sqrt(2/m.sum()):.1e})", flush=True)
        pw = np.array([F.fold(y, ph * (1 + d), [1])[0][2] for d in F.DELTAS])
        print(f"   wrong clocks at k=1: {np.sum(pw <= r[0][2])} of {len(pw)} reach p <= {r[0][2]:.1e} (lowest {pw.min():.1e})", flush=True)
