#!/usr/bin/env python3
"""EOVSA pilot fold as amended (EOVSA_PILOT_PREREG.txt, Amendment 1, sha256 945c2a89..., 2026-09-27T20:48).
Noise per series and bit length from 40 wrong-rate p-mode clocks; significance by rank among 5000 time slides.
Usage: eovsa_fold2.py REDDIR RADIO_RED_DIR"""
import sys, os, glob, math, time, numpy as np
RD, RRD = sys.argv[1], sys.argv[2]
sys.argv = ["fold_norp_pmode.py", RRD, "8"]
sys.path.insert(0, os.path.expanduser("~/radio"))
import fold_norp_pmode as F
JD2010 = 2455197.5; KS = [1, 2, 3, 4, 5, 6]; THR = 0.01 / 25; NSL = 5000
BSETS = [([0], "2.98"), ([1], "5.51"), ([2], "9.49"), ([3], "15.50"), ([0, 1, 2, 3], "all")]
def runmean(tt, x, W):
    c = np.concatenate([[0], np.cumsum(x)]); lo = np.searchsorted(tt, tt - W / 2); hi = np.searchsorted(tt, tt + W / 2, side="right")
    return (c[hi] - c[lo]) / np.maximum(hi - lo, 1)
if __name__ == "__main__":
    import warnings; warnings.filterwarnings("ignore")
    t_start = time.time()
    scans = []
    for f in sorted(glob.glob(os.path.join(RD, "IDB*.npz"))):
        z = np.load(f)
        if str(z["source"]) == "Sun": scans.append((z["t10"] - JD2010, [tuple(b) for b in z["bl"]], z["V"], z["fc"]))
    fc = scans[0][3]; NS = len(scans); ser = {}
    for t, bls, V, _ in scans:
        for bi, bl in enumerate(bls):
            for pi in range(2):
                for k in range(4):
                    v = V[:, bi, pi, k]; ok = np.isfinite(v) & (np.abs(v) > 0)
                    if ok.sum() < 12: continue
                    ph = np.unwrap(np.angle(v[ok]))
                    if np.std(ph - ph.mean()) < np.radians(30): ser.setdefault((bl, pi, k), []).append((t[ok], np.angle(v[ok])))
    used = {key: sc for key, sc in ser.items() if len(sc) >= 0.5 * NS}
    TT, TAU, SID, BAND, BL = [], [], [], [], []
    for si, ((bl, pi, k), sc) in enumerate(used.items()):
        t = np.concatenate([a for a, b in sc]); ph = np.concatenate([b for a, b in sc]); o = np.argsort(t); t, ph = t[o], ph[o]
        seg = np.concatenate([[0], np.cumsum(np.diff(t) * 86400 > 60)]); tau = np.empty_like(ph)
        for sg in np.unique(seg):
            m = seg == sg; u = np.unwrap(ph[m]) / (2 * np.pi * fc[k] * 1e9) * 1e12; tau[m] = u - runmean(t[m], u, 1 / 24)
        TT.append(t); TAU.append(tau); SID.append(np.full(len(t), si)); BAND.append(k); BL.append(bl)
    T = np.concatenate(TT); Y = np.concatenate(TAU); SID = np.concatenate(SID); BAND = np.array(BAND); NSER = len(BAND)
    NPTS = np.bincount(SID, minlength=NSER).astype(float)
    print(f"{NS} solar scans; series per band {[int((BAND==k).sum()) for k in range(4)]}; {len(T)} delay samples", flush=True)
    tg, phm, gapm = F.golf_full("MEAN"); _, _, gap1 = F.golf_full("PM1"); _, _, gap2 = F.golf_full("PM2"); gap = gapm | gap1 | gap2
    def clock(shift):
        ts = T + shift; idx = np.round((ts - tg[0]) * 86400 / F.DTG).astype(np.int64)
        v = (idx >= 0) & (idx < len(tg)); v[v] &= ~gap[idx[v]]
        ph = np.zeros(len(T)); ph[v] = np.interp(ts[v], tg, phm); return ph, v
    def zk(ph, v, y, k):
        e = y * np.exp(-2j * np.pi * ph / k) * v; n = np.bincount(SID, weights=v.astype(float), minlength=NSER)
        zr = np.bincount(SID, weights=e.real, minlength=NSER); zi = np.bincount(SID, weights=e.imag, minlength=NSER)
        return 2 * (zr + 1j * zi) / np.maximum(n, 1), n
    def Sstats(ph, v, y, Nnoise):
        out = {}
        for k in KS:
            z, n = zk(ph, v, y, k); q = np.abs(z)**2 / Nnoise[k]
            for bset, name in BSETS: out[(name, k)] = float(q[np.isin(BAND, bset)].sum())
        return out
    ph0, v0 = clock(0.0)
    rng = np.random.default_rng(11); SCW = 1 + rng.choice([-1, 1], 40) * rng.uniform(0.015, 0.025, 40)
    Nn = {k: np.mean([np.abs(zk(ph0 * s, v0, Y, k)[0])**2 for s in SCW], axis=0) for k in KS}
    true = Sstats(ph0, v0, Y, Nn)
    # halves (for the leading test, chosen after the true statistic is computed; ranked against the same slides' halves)
    tsplit = float((np.datetime64("2019-04-19") - np.datetime64("2010-01-01")).astype(int)); H1 = T < tsplit
    slides, used_sl, tried = [], 0, 0
    rs = np.random.default_rng(23)
    while used_sl < NSL:
        tried += 1; d = rs.uniform(1, 912) * rs.choice([-1, 1]); ph, v = clock(d)
        cov = np.bincount(SID, weights=v.astype(float), minlength=NSER) / NPTS
        if cov.min() < 0.8: continue
        s = Sstats(ph, v, Y, Nn)
        s["h1"] = {k: float((np.abs(zk(ph, v & H1, Y, k)[0])**2 / Nn[k]).sum()) for k in KS}
        s["h2"] = {k: float((np.abs(zk(ph, v & ~H1, Y, k)[0])**2 / Nn[k]).sum()) for k in KS}
        slides.append(s); used_sl += 1
        if used_sl % 1000 == 0: print(f"  {used_sl} slides used ({tried} tried), {time.time()-t_start:.0f} s", flush=True)
    def rankp(key, val): a = np.array([s[key] for s in slides]); return (1 + np.sum(a >= val)) / (1 + len(a))
    P = {key: rankp(key, val) for key, val in true.items()}
    print(f"threshold p < {THR:.1e}; minimum attainable p {1/(1+NSL):.1e}")
    for (name, k), p in sorted(P.items(), key=lambda x: x[1]):
        if k == 1: continue
        print(f"  {name:>5} GHz  k={k}  S/E[S_slides] {true[(name,k)]/np.mean([s[(name,k)] for s in slides]):6.3f}  rank p {p:.1e}  {'PASSES' if p < THR else ''}")
    print("  k=1 (not counted): " + ", ".join(f"{n} {P[(n,1)]:.2e}" for _, n in BSETS))
    lead = min(((n, k) for (n, k) in P if k > 1), key=lambda x: P[x]); ln, lk = lead
    for hk, lab in (("h1", "Apr 15-18"), ("h2", "Apr 19-21")):
        m = v0 & (H1 if hk == "h1" else ~H1); val = float((np.abs(zk(ph0, m, Y, lk)[0])**2 / Nn[lk]).sum())
        a = np.array([s[hk][lk] for s in slides]); print(f"  leading test all-bands-combined analogue k={lk}, {lab}: rank p {(1+np.sum(a>=val))/(1+len(a)):.1e}")
    z, n = zk(ph0, v0, Y, lk); exc = np.sqrt(np.maximum(np.abs(z)**2 - Nn[lk], 0))
    print(f"  leading {ln} GHz k={lk}: noise-subtracted amplitude per band (ps): " + ", ".join(f"{fc[b]:.1f} GHz {np.sqrt(np.mean(exc[BAND==b]**2)):.3f}" for b in range(4)))
    sgn = {bl: s for bl, s in zip(sorted(set(BL)), np.random.default_rng(29).choice([-1, 1], len(set(BL))))}
    SGN = np.array([sgn[BL[i]] for i in range(NSER)])[SID]
    for kin in (4, 2):
        for A in (0.03, 0.1, 0.3, 1.0, 3.0):
            hits = {name: 0 for _, name in BSETS}
            for trial in range(5):
                ph00 = np.random.default_rng(100 + trial).uniform(0, 1)
                yi = Y + A * SGN * np.sign(np.sin(2 * np.pi * (ph0 / kin + ph00)))
                s = Sstats(ph0, v0, yi, Nn)
                for name in hits: hits[name] += rankp((name, kin), s[(name, kin)]) < THR
            print(f"  injection k={kin} square-wave delay {A:.2f} ps: recovered " + ", ".join(f"{n}:{h}/5" for n, h in hits.items()), flush=True)
    print(f"DONE {time.time()-t_start:.0f} s")
