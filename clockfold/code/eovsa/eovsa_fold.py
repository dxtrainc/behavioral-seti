#!/usr/bin/env python3
"""EOVSA pilot fold, exactly as EOVSA_PILOT_PREREG.txt (sha256 a43afd38..., 2026-09-27T19:34).
Usage: eovsa_fold.py REDDIR RADIO_RED_DIR(for the GOLF helper import)"""
import sys, os, glob, math, numpy as np
from scipy.stats import chi2
RD, RRD = sys.argv[1], sys.argv[2]
sys.argv = ["fold_norp_pmode.py", RRD, "8"]
sys.path.insert(0, os.path.expanduser("~/radio"))
import fold_norp_pmode as F
JD2010 = 2455197.5; KS = [1, 2, 3, 4, 5, 6]; ALPHA = 0.01; NTEST = 25
def runmean(tt, x, W):
    c = np.concatenate([[0], np.cumsum(x)]); lo = np.searchsorted(tt, tt - W / 2); hi = np.searchsorted(tt, tt + W / 2, side="right")
    return (c[hi] - c[lo]) / np.maximum(hi - lo, 1)
if __name__ == "__main__":
    import warnings; warnings.filterwarnings("ignore")
    scans = []
    for f in sorted(glob.glob(os.path.join(RD, "IDB*.npz"))):
        z = np.load(f)
        if str(z["source"]) == "Sun": scans.append((z["t10"] - JD2010, [tuple(b) for b in z["bl"]], z["V"], z["fc"]))
    fc = scans[0][3]; NS = len(scans)
    # ---- series: (bl, pol, band) -> list of (t, phase) per coherent scan ----
    ser = {}
    for t, bls, V, _ in scans:
        for bi, bl in enumerate(bls):
            for pi in range(2):
                for k in range(4):
                    v = V[:, bi, pi, k]; ok = np.isfinite(v) & (np.abs(v) > 0)
                    if ok.sum() < 12: continue
                    ph = np.unwrap(np.angle(v[ok]))
                    if np.std(ph - ph.mean()) < np.radians(30): ser.setdefault((bl, pi, k), []).append((t[ok], np.angle(v[ok])))
    used = {key: sc for key, sc in ser.items() if len(sc) >= 0.5 * NS}
    print(f"{NS} solar scans; series used per band: {[sum(1 for key in used if key[2]==k) for k in range(4)]}", flush=True)
    # ---- delay series ----
    TT, TAU, BAND, BL = [], [], [], []
    for (bl, pi, k), sc in used.items():
        t = np.concatenate([a for a, b in sc]); ph = np.concatenate([b for a, b in sc]); o = np.argsort(t); t, ph = t[o], ph[o]
        seg = np.concatenate([[0], np.cumsum(np.diff(t) * 86400 > 60)]); tau = np.empty_like(ph)
        for sg in np.unique(seg):
            m = seg == sg; u = np.unwrap(ph[m]) / (2 * np.pi * fc[k] * 1e9) * 1e12
            tau[m] = u - runmean(t[m], u, 1 / 24)
        TT.append(t); TAU.append(tau); BAND.append(k); BL.append(bl)
    tg, phm, gapm = F.golf_full("MEAN"); _, _, gap1 = F.golf_full("PM1"); _, _, gap2 = F.golf_full("PM2"); gap = gapm | gap1 | gap2
    def zs(shift_days=0.0, inj=None):
        """per series: dict k -> (z, sigma); shift = time slide of the GOLF phase"""
        out = []
        for i, (t, tau) in enumerate(zip(TT, TAU)):
            ts = t + shift_days; idx = np.round((ts - tg[0]) * 86400 / F.DTG).astype(np.int64)
            ok = (idx >= 0) & (idx < len(tg)); ok[ok] &= ~gap[idx[ok]]
            if ok.sum() < 100: out.append(None); continue
            ph = np.interp(ts[ok], tg, phm); y = tau[ok].copy()
            if inj is not None: y = y + inj(i, ph)
            s = np.std(y) * math.sqrt(2 / len(y))
            out.append({k: (2 * np.mean(y * np.exp(-2j * np.pi * ph / k)), s) for k in KS})
        return out
    def stats(Z):
        res = {}
        for bset, name in [([0], "2.98"), ([1], "5.51"), ([2], "9.49"), ([3], "15.50"), ([0, 1, 2, 3], "all")]:
            for k in KS:
                terms = [abs(z[k][0])**2 / z[k][1]**2 for z, b in zip(Z, BAND) if z is not None and b in bset]
                S = float(np.sum(terms)); dof = 2 * len(terms); res[(name, k)] = (S, dof, float(chi2.sf(S, dof)))
        return res
    true = stats(zs()); thr = ALPHA / NTEST
    print(f"threshold (Bonferroni over {NTEST} tests, k=2..6): p < {thr:.1e}")
    for (name, k), (S, dof, p) in sorted(true.items(), key=lambda x: x[1][2]):
        if k == 1: continue
        print(f"  {name:>5} GHz  k={k}  S {S:8.1f} / {dof} dof  p {p:.2e}  {'PASSES' if p < thr else ''}")
    for name in ("2.98", "5.51", "9.49", "15.50", "all"):
        S, dof, p = true[(name, 1)]; print(f"  k=1 (not counted) {name:>5} GHz: p {p:.2e}")
    # ---- slides ----
    rng = np.random.default_rng(23); sh = rng.uniform(1, 5 * 365, 200) * rng.choice([-1, 1], 200)
    allp, minp = [], []
    for d in sh:
        r = stats(zs(d)); ps = [v[2] for (n, k), v in r.items() if k > 1]; allp += ps; minp.append(min(ps))
    allp, minp = np.array(allp), np.array(minp)
    print(f"slides (200): fraction of slide p < 0.01: {np.mean(allp < 0.01)*100:.2f}% (expect 1%); slides with any test < threshold: {np.sum(minp < thr)}/200; "
          f"99th percentile of per-slide minimum p: {np.percentile(minp, 1):.1e}")
    emp = min(thr, float(np.percentile(minp, 1)))
    if np.sum(minp < thr) > 1: print(f"  analytic null NOT reproduced: EMPIRICAL threshold {emp:.1e} (pre-registered rule)")
    # ---- halves and band consistency for the leading counted test ----
    lead = min(((n, k) for (n, k) in true if k > 1), key=lambda x: true[x][2]); ln, lk = lead
    for lo, hi, lab in ((-1e9, (np.datetime64("2019-04-19") - np.datetime64("2010-01-01")).astype(int), "Apr 15-18"),
                        ((np.datetime64("2019-04-19") - np.datetime64("2010-01-01")).astype(int), 1e9, "Apr 19-21")):
        keepT = [(t >= lo) & (t < hi) for t in TT]; T0, U0 = TT[:], TAU[:]
        TT[:] = [t[m] for t, m in zip(T0, keepT)]; TAU[:] = [u[m] for u, m in zip(U0, keepT)]
        r = stats(zs()); print(f"  leading test {ln} GHz k={lk}, {lab}: p {r[(ln, lk)][2]:.2e}"); TT[:], TAU[:] = T0, U0
    Zt = zs(); amps = {k: [] for k in range(4)}
    for z, b in zip(Zt, BAND):
        if z is not None: amps[b].append(abs(z[lk][0]))
    print(f"  leading k={lk}: median |z| per band (ps): " + ", ".join(f"{fc[b]:.1f} GHz {np.median(a):.3f}" for b, a in amps.items() if a))
    # ---- injection ----
    rbl = {bl: s for bl, s in zip(sorted(set(BL)), np.random.default_rng(29).choice([-1, 1], len(set(BL))))}
    for kin in (4, 2):
        for A in (0.03, 0.1, 0.3, 1.0):
            hits = {name: 0 for name in ("2.98", "5.51", "9.49", "15.50", "all")}
            for trial in range(5):
                ph0 = np.random.default_rng(100 + trial).uniform(0, 1)
                inj = lambda i, ph, A=A, kin=kin, ph0=ph0: A * rbl[BL[i]] * np.sign(np.sin(2 * np.pi * (ph / kin + ph0)))
                r = stats(zs(0.0, inj))
                for name in hits: hits[name] += r[(name, kin)][2] < emp
            print(f"  injection k={kin} square-wave delay {A:.2f} ps (random sign per baseline): recovered " + ", ".join(f"{n}:{h}/5" for n, h in hits.items()), flush=True)
    print("DONE")
