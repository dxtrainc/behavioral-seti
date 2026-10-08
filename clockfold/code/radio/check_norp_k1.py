#!/usr/bin/env python3
"""Is the faint k = 1 signal (NoRP flux folded on the GOLF p-mode phase, 9.4 GHz p = 1.7e-4) real? (2026-09-27)
Same data, clock and cleaning as fold_norp_pmode.py. For each frequency:
  - all data; each half (1996-2008, 2009-2022); activity terciles (days ranked by their own mean 9.4 GHz log flux)
  - p at k = 1, the fitted sinusoid's fractional amplitude and phase (a real signal keeps its phase)
  - the 40 wrong clocks at k = 1: empirical rank of the true-clock p
  - amplitude as disc-averaged brightness temperature, T_b = S c^2 / (2 k nu^2 Omega_sun), to compare with
    Morita (1979): no 5-min oscillation in Toyokawa total flux, upper limits 2.7 K (9.4 GHz), 5.1 K (3.75),
    13 K (2.0), 53 K (1.0 GHz), from ~600 h in 1977-78.
Usage: check_norp_k1.py RED_DIR"""
import sys, math, numpy as np
RD = sys.argv[1]
sys.argv = ["fold_norp_pmode.py", RD, "8"]
import fold_norp_pmode as F
KB, C, OMEGA = 1.380649e-23, 2.998e8, 6.8e-5
def amp(y, ph):
    z = np.mean(y * np.exp(-2j * np.pi * ph)); return 2 * abs(z), math.degrees(np.angle(z)) % 360
if __name__ == "__main__":
    import warnings; warnings.filterwarnings("ignore")
    tg, phm, gapm = F.golf_full("MEAN"); _, _, gap1 = F.golf_full("PM1"); _, _, gap2 = F.golf_full("PM2")
    t, L = F.load_norp()
    inr = (t > tg[0]) & (t < tg[-1]); t, L = t[inr], L[inr]
    idx = np.clip(np.round((t - tg[0]) * 86400 / F.DTG).astype(np.int64), 0, len(tg) - 1)
    okc = ~(gapm[idx] | gap1[idx] | gap2[idx]); PH = np.interp(t, tg, phm)
    day = np.floor(t).astype(np.int64)
    g94 = np.isfinite(L[:, 3])
    u, inv = np.unique(day[g94], return_inverse=True)
    dm = np.bincount(inv, weights=L[g94, 3]) / np.bincount(inv); act = dict(zip(u, dm))
    q1, q2 = np.percentile(dm, [33.3, 66.7])
    half = (np.datetime64("2009-01-01") - np.datetime64("2010-01-01")).astype(int)   # days since 2010 for 2009-01-01
    FREQS = [1.0, 2.0, 3.75, 9.4]
    for q in range(4):
        g = okc & np.isfinite(L[:, q]); tt = t[g]; x = L[g, q]
        yv = x - F.runmean(tt, x, 0.25)
        wi = np.floor(tt / 27.0).astype(np.int64); keep = np.ones(len(yv), bool)
        for w_ in np.unique(wi):
            m_ = wi == w_; r_ = yv[m_]; sg = 1.4826 * np.median(np.abs(r_ - np.median(r_))); keep[m_] = np.abs(r_) <= 5 * max(sg, 1e-12)
        gi = np.flatnonzero(g)[keep]; tt = t[gi]; y = L[gi, q] - F.runmean(tt, L[gi, q], 0.25); ph = PH[gi]
        S = float(np.exp(np.median(L[gi, q]))) * 1e-22; nu = FREQS[q] * 1e9
        Tb = S * C**2 / (2 * KB * nu**2 * OMEGA)
        a = np.array([act.get(dd, np.nan) for dd in np.floor(tt).astype(np.int64)])
        subsets = {"all": np.ones(len(tt), bool), "1996-2008": tt < half, "2009-2022": tt >= half,
                   "low activity": a < q1, "mid activity": (a >= q1) & (a < q2), "high activity": a >= q2}
        print(f"== {FREQS[q]} GHz: median flux {S/1e-22:.0f} SFU, disc-average T_b {Tb:.0f} K", flush=True)
        for name, m in subsets.items():
            if m.sum() < 1e5: continue
            r = F.fold(y[m], ph[m], [1]); A, phs = amp(y[m], ph[m])
            p = r[0][2] if r else float("nan")
            print(f"   {name:14s} n {m.sum():9d}  p(k=1) {p:.1e}  amplitude {A:.2e} (= {A*Tb:.2f} K)  phase {phs:5.0f} deg", flush=True)
        pw = [F.fold(y, ph * (1 + d), [1]) for d in F.DELTAS]; pw = np.array([r[0][2] for r in pw if r])
        ptrue = F.fold(y, ph, [1])[0][2]
        print(f"   wrong clocks at k=1: {np.sum(pw <= ptrue)} of {len(pw)} reach p <= {ptrue:.1e} (lowest {pw.min():.1e})", flush=True)
