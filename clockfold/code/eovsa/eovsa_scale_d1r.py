#!/usr/bin/env python3
"""[D1 Amendment 3 copy: Part R p-values calibrated against the pooled wrong-clock tests per band set] [D1 copy, D1_PREREG Amendment 2: dry GOLF shift -1000.3 d, TSPLIT 2019-07-28] EOVSA scale-up folds, as EOVSA_SCALEUP_PREREG.txt (sha256 1931861a..., 2026-09-28T05:33). Part P (p-mode clock) and
Part R (rotation clocks) on parallel-hand delay series.
DRYRUN=1: Part P shifts the GOLF clock by 1000.3 d; Part R gives each UT day a random clock phase (Amendment 2). Both are nulls.
Usage: eovsa_scale.py REDDIR RADIO_RED_DIR P|R|PR [NPROC]"""
import sys, os, glob, math, time, numpy as np
RD, RRD, PARTS = sys.argv[1], sys.argv[2], sys.argv[3]; NPROC = int(sys.argv[4]) if len(sys.argv) > 4 else 32
sys.argv = ["fold_norp_pmode.py", RRD, "8"]
sys.path.insert(0, os.path.expanduser("~/radio"))
import fold_norp_pmode as F
from carrington import L0_deg
from scipy.stats import gamma as gdist
from multiprocessing import Pool
JD2010 = 2455197.5; DRY = -1000.3 if os.environ.get("DRYRUN") == "1" else 0.0                      # D1 Amendment 2: backwards, inside GOLF
BSETS = [([0], "2.98"), ([1], "5.51"), ([2], "9.49"), ([3], "15.50"), ([0, 1, 2, 3], "all")]
TSPLIT = float((np.datetime64("2019-07-28") - np.datetime64("2010-01-01")).astype(int))  # D1 Amendment 2: midpoint of the D1 span
def runmean(tt, x, W):
    c = np.concatenate([[0], np.cumsum(x)]); lo = np.searchsorted(tt, tt - W / 2); hi = np.searchsorted(tt, tt + W / 2, side="right")
    return (c[hi] - c[lo]) / np.maximum(hi - lo, 1)
def build(detrend):
    """series -> 60-s binned delay (ps). detrend 'runmean1h' (Part P) or 'quad' (Part R, per segment)."""
    scans = []
    for f in sorted(glob.glob(os.path.join(RD, "IDB*.npz"))):
        z = np.load(f)
        if str(z["source"]) != "Sun": continue
        pols = list(z["pols"]) if "pols" in z.files else [-5, -6]
        pi_par = [pols.index(p) for p in (-5, -6)]
        scans.append((z["t10"] - JD2010, [tuple(b) for b in z["bl"]], z["V"][:, :, pi_par, :], z["fc"]))
    fc = scans[0][3]; NS = len(scans); ser, present = {}, {}
    for t, bls, V, _ in scans:
        for bi, bl in enumerate(bls):
            present[bl] = present.get(bl, 0) + 1
            for pi in range(2):
                for k in range(4):
                    v = V[:, bi, pi, k]; ok = np.isfinite(v) & (np.abs(v) > 0)
                    if ok.sum() < 12: continue
                    ph = np.unwrap(np.angle(v[ok]))
                    if np.std(ph - ph.mean()) < np.radians(30): ser.setdefault((bl, pi, k), []).append((t[ok], np.angle(v[ok])))
    used = {key: sc for key, sc in ser.items() if present[key[0]] >= 0.2 * NS and len(sc) >= 0.5 * present[key[0]]}
    TT, YY, SID, BAND, BL = [], [], [], [], []
    for si, ((bl, pi, k), sc) in enumerate(used.items()):
        t = np.concatenate([a for a, b in sc]); ph = np.concatenate([b for a, b in sc]); o = np.argsort(t); t, ph = t[o], ph[o]
        seg = np.concatenate([[0], np.cumsum(np.diff(t) * 86400 > 60)]); tau = np.empty_like(ph)
        for sg in np.unique(seg):
            m = seg == sg; u = np.unwrap(ph[m]) / (2 * np.pi * fc[k] * 1e9) * 1e12
            if detrend == "runmean1h": tau[m] = u - runmean(t[m], u, 1 / 24)
            else:
                x = t[m] - t[m].mean(); deg = 2 if m.sum() > 30 else 0; tau[m] = u - np.polyval(np.polyfit(x, u, deg), x)
        b = np.floor(t * 1440).astype(np.int64); ub, inv = np.unique(b, return_inverse=True); c = np.bincount(inv)
        keep = c >= 3; yb = np.bincount(inv, weights=tau)[keep] / c[keep]; tb = (ub[keep] + 0.5) / 1440
        TT.append(tb); YY.append(yb); SID.append(np.full(len(tb), si)); BAND.append(k); BL.append(bl)
    return (np.concatenate(TT), np.concatenate(YY), np.concatenate(SID), np.array(BAND), BL, fc, NS)
# ---------------- Part P ----------------
G = {}
def p_init(Tq, Yq, Sq, NSERq, Nnq, BANDq, gq, H1q):
    G.update(T=Tq, Y=Yq, SID=Sq, NSER=NSERq, Nn=Nnq, BAND=BANDq, H1=H1q); G["tg"], G["phm"], G["gap"] = gq
def p_clock(shift):
    tg, phm, gap = G["tg"], G["phm"], G["gap"]; ts = G["T"] + shift + DRY
    idx = np.round((ts - tg[0]) * 86400 / F.DTG).astype(np.int64); v = (idx >= 0) & (idx < len(tg)); v[v] &= ~gap[idx[v]]
    ph = np.zeros(len(ts)); ph[v] = np.interp(ts[v], tg, phm); return ph, v
def p_z(ph, v, y, k, mask=None):
    w = v if mask is None else (v & mask)
    e = y * np.exp(-2j * np.pi * ph / k) * w; n = np.bincount(G["SID"], weights=w.astype(float), minlength=G["NSER"])
    return 2 * (np.bincount(G["SID"], weights=e.real, minlength=G["NSER"]) + 1j * np.bincount(G["SID"], weights=e.imag, minlength=G["NSER"])) / np.maximum(n, 1), n
def p_stats(ph, v, y, mask=None):
    out = {}
    for k in range(1, 7):
        z, n = p_z(ph, v, y, k, mask); q = np.abs(z)**2 / G["Nn"][k]
        for bset, name in BSETS: out[(name, k)] = float(q[np.isin(G["BAND"], bset)].sum())
    return out
def p_slide(d):
    ph, v = p_clock(d); cov = np.bincount(G["SID"], weights=v.astype(float), minlength=G["NSER"]) / np.bincount(G["SID"], minlength=G["NSER"])
    if cov.min() < 0.8: return None
    s = p_stats(ph, v, G["Y"]); s["h1"] = p_stats(ph, v, G["Y"], G["H1"]); s["h2"] = p_stats(ph, v, G["Y"], ~G["H1"]); return s
def part_p():
    t0 = time.time(); T, Y, SID, BAND, BL, fc, NS = build("runmean1h"); NSER = len(BAND)
    print(f"[P] {NS} solar scans; series per band {[int((BAND==k).sum()) for k in range(4)]}; {len(T)} 60-s bins{' [DRYRUN]' if DRY else ''}", flush=True)
    tg, phm, gapm = F.golf_full("MEAN"); _, _, g1 = F.golf_full("PM1"); _, _, g2 = F.golf_full("PM2")
    H1 = T < TSPLIT; p_init(T, Y, SID, NSER, None, BAND, (tg, phm, gapm | g1 | g2), H1)
    ph0, v0 = p_clock(0.0); rng = np.random.default_rng(11); SCW = 1 + rng.choice([-1, 1], 40) * rng.uniform(0.015, 0.025, 40)
    Nn = {k: np.mean([np.abs(p_z(ph0 * s, v0, Y, k)[0])**2 for s in SCW], axis=0) for k in range(1, 7)}; G["Nn"] = Nn
    true = p_stats(ph0, v0, Y); th1 = p_stats(ph0, v0, Y, H1); th2 = p_stats(ph0, v0, Y, ~H1)
    rs = np.random.default_rng(23); shifts = rs.uniform(1, 912, 12000) * rs.choice([-1, 1], 12000)
    with Pool(NPROC) as pool:                                   # workers inherit G by fork (no pickled copies)
        sl = []
        for s_ in pool.imap(p_slide, shifts, chunksize=20):
            if s_ is not None: sl.append(s_)
            if len(sl) >= 5000: break                               # stop at 5000 usable slides; the pool is then closed
    cov0 = np.bincount(SID, weights=v0.astype(float), minlength=NSER) / np.bincount(SID, minlength=NSER)
    print(f"[P] {len(sl)} slides ({time.time()-t0:.0f} s); true-clock coverage per series min {cov0.min():.2f} median {np.median(cov0):.2f} (slides need >= 0.80)", flush=True)
    rank = lambda key, val, src=None: (1 + sum((s if src is None else s[src])[key] >= val for s in sl)) / (1 + len(sl))
    THR = 0.01 / 25; P = {key: rank(key, v) for key, v in true.items()}
    for (name, k), p in sorted(P.items(), key=lambda x: x[1]):
        if k == 1: continue
        print(f"  {name:>5} GHz k={k}  S/E {true[(name,k)]/np.mean([s[(name,k)] for s in sl]):5.2f}  rank p {p:.1e}  {'PASSES' if p < THR else ''}")
    print("  k=1 (not counted): " + ", ".join(f"{n} {P[(n,1)]:.2e}" for _, n in BSETS))
    lead = min((key for key in P if key[1] > 1), key=lambda x: P[x])
    print(f"  leading {lead}: halves rank p {rank(lead, th1[lead], 'h1'):.1e} (Apr 1-May 15), {rank(lead, th2[lead], 'h2'):.1e} (May 16-Jun 30)")
    z, n = p_z(ph0, v0, Y, lead[1]); exc = np.sqrt(np.maximum(np.abs(z)**2 - Nn[lead[1]], 0))
    print("  noise-subtracted amplitude per band (ps): " + ", ".join(f"{fc[b]:.1f} GHz {np.sqrt(np.mean(exc[BAND==b]**2)):.3f}" for b in range(4)))
    sgn = dict(zip(sorted(set(BL)), np.random.default_rng(29).choice([-1, 1], len(set(BL))))); SG = np.array([sgn[b] for b in BL])[SID]
    for kin in (4, 2):
        for A in (0.03, 0.1, 0.3, 1.0):
            hits = {n: 0 for _, n in BSETS}
            for tr in range(5):
                ph00 = np.random.default_rng(100 + tr).uniform(0, 1); s = p_stats(ph0, v0, Y + A * SG * np.sign(np.sin(2 * np.pi * (ph0 / kin + ph00))))
                for n in hits: hits[n] += rank((n, kin), s[(n, kin)]) < THR
            print(f"  [P] injection k={kin} {A:.2f} ps: " + ", ".join(f"{n}:{h}/5" for n, h in hits.items()), flush=True)
# ---------------- Part R ----------------
# Amendment 4: synodic clocks take Earth's TRUE orbital motion from the Carrington ephemeris (phase = phic + (W - W_carr) t / 360,
# W sidereal deg/d), instead of the mean motion 0.9856 deg/d, which left an annual +-2.06 deg phase error; and SIDEREAL
# versions (uniform in time: the Sun's own rotation, for an observer anywhere) are added. RATE = mean frequency, cycles/day.
W_CARR, W_EQ, W_CORE = 14.1844, 14.713, 430e-9 * 86400 * 360
RATE = {"carr": 1 / 27.2753, "eq": (W_EQ - 0.9856) / 360.0, "core": (W_CORE - 0.9856) / 360.0,
        "carrS": W_CARR / 360.0, "eqS": W_EQ / 360.0, "coreS": W_CORE / 360.0}
M = 2048; J = np.concatenate([np.arange(-60, -4), np.arange(5, 61)]); PMIN, PMAX = 1.28 / 24, 8 / 24; NOTCH = 2.5 / 27; SIDDAY = 0.99727
def ks_for(c): k = np.arange(8, 513); P_ = 1 / (k * RATE[c]); return k[(P_ >= PMIN) & (P_ <= PMAX)]
def r_series(args):
    """one series, one clock, all scale factors: power ratios r at each harmonic."""
    y, base, ks, scs = args; out = []
    for sc in scs:
        ph = base * sc; ph = ph - ph.min(); Phi = int(math.floor(ph.max()))
        if Phi < 2: out.append(np.full(len(ks), np.nan)); continue          # Amendment 1: < 2 cycles has no off-harmonic decoys
        keep = ph < Phi; S = np.bincount(np.floor(ph[keep] * M).astype(np.int64), weights=y[keep], minlength=Phi * M)
        P_ = np.abs(np.fft.rfft(S))**2; m = ks * Phi; idx = m[:, None] + J[None, :]
        ok = (idx % Phi != 0) & (idx > 0) & (idx < len(P_))
        null = np.where(ok, P_[np.clip(idx, 0, len(P_) - 1)], 0).sum(1) / np.maximum(ok.sum(1), 1)
        out.append(np.where(m < len(P_), P_[np.minimum(m, len(P_) - 1)] / null, np.nan))
    return np.array(out)
def part_r():
    t0 = time.time(); T, Y, SID, BAND, BL, fc, NS = build("quad"); NSER = len(BAND)
    print(f"[R] series per band {[int((BAND==k).sum()) for k in range(4)]}; {len(T)} 60-s bins{' [DRYRUN]' if DRY else ''}", flush=True)
    L0 = L0_deg(T); frac = (-L0 / 360) % 1; phic = frac + np.round(T / 27.2753 - frac)
    BASE = {"carr": phic, "eq": phic + (W_EQ - W_CARR) * T / 360.0, "core": phic + (W_CORE - W_CARR) * T / 360.0,
            "carrS": T * RATE["carrS"], "eqS": T * RATE["eqS"], "coreS": T * RATE["coreS"]}
    if DRY:   # Amendment 2: a time shift only adds a constant phase to a uniform clock (fold power unchanged), so it is
              # NOT blind for Part R; instead each UT day gets its own random phase, which destroys day-to-day coherence
        _, dix = np.unique(np.floor(T).astype(np.int64), return_inverse=True); U = np.random.default_rng(99).uniform(0, 1, dix.max() + 1)[dix]
        BASE = {c: b + U for c, b in BASE.items()}
    rng = np.random.default_rng(11); SC = np.concatenate([[1.0], 1 + rng.choice([-1, 1], 40) * rng.uniform(0.015, 0.025, 40)])
    H1 = T < TSPLIT; sgn = dict(zip(sorted(set(BL)), np.random.default_rng(29).choice([-1, 1], len(set(BL)))))
    def run(Yv, mask=None, scs=SC, clocks=RATE):
        R = {}
        with Pool(NPROC) as pool:
            for c in clocks:
                jobs = []
                for s_ in range(NSER):
                    m = SID == s_
                    if mask is not None: m = m & mask
                    jobs.append((Yv[m], BASE[c][m], ks_for(c), scs))
                R[c] = np.array(pool.map(r_series, jobs, chunksize=4))            # (NSER, nsc, nk)
        return R
    R = run(Y)
    print("[R] series usable per clock (>= 2 cycles): " + ", ".join(f"{c} {int(np.sum(np.isfinite(R[c][:, 0, 0])))}/{NSER}" for c in RATE), flush=True)
    def S_of(Rc, si, bset):
        sel = np.isin(BAND, bset); r = Rc[sel, si, :]; nser = np.sum(np.isfinite(r), 0); S = np.nansum(r, 0)
        return S, nser, np.where(nser > 0, gdist.sf(S, np.maximum(nser, 1)), np.nan)
    def tests(Rd, si):
        out = []
        for c in RATE:
            ks = ks_for(c); f = ks * SC[si] * RATE[c]
            for bset, name in BSETS:
                S, n, p = S_of(Rd[c], si, bset); out += [(name, c, int(k), float(pp), float(ff)) for k, pp, ff in zip(ks, p, f) if np.isfinite(pp)]
        return out
    def daynotch(f): return (min(abs(f - round(f)), abs(f - round(f * SIDDAY) / SIDDAY)) < NOTCH) and f > 0.5
    def lines(excl):
        L = {}
        for si in range(1, len(SC)):
            if si == excl: continue
            for name, c, k, p, f in tests(R, si):
                if p < 1e-4: L.setdefault(name, []).append(f)
        return {n: np.array(v) for n, v in L.items()}
    TOL = 2.0 / (T.max() - T.min())
    def counted(si, L):
        return [x for x in tests(R, si) if not daynotch(x[4]) and not (x[0] in L and np.min(np.abs(L[x[0]] - x[4])) < TOL)]
    kept = counted(0, lines(None))
    if not kept: print("[R] NO COUNTED TESTS: aborting Part R", flush=True); return
    # ---- D1 Amendment 3: each nominal p is replaced by its calibrated value q = the fraction of the pooled wrong-clock tests
    # (same band set, each wrong clock with its own leave-one-out line mask, as counted) at or below p. Where fewer than 10
    # pooled tests lie at or below p, q follows a power law anchored at the 10th-lowest pooled p (p10) with the log-log slope
    # fitted on [p10, 1e-2]. q is never smaller than p (calibration can only make a test less significant).
    WT = {si: counted(si, lines(si)) for si in range(1, len(SC))}
    def calib(excl=None):
        C = {}
        for _, nm in BSETS:
            pw = np.sort(np.array([x[3] for si in WT if si != excl for x in WT[si] if x[0] == nm])); N = len(pw)
            p10 = pw[9]; g = np.logspace(np.log10(p10), -2, 20); Fg = np.searchsorted(pw, g, side="right") / N
            b = np.polyfit(np.log10(g), np.log10(Fg), 1)[0]; C[nm] = (pw, N, p10, b)
        return C
    def pcal(C, nm, p):
        pw, N, p10, b = C[nm]
        q = np.searchsorted(pw, p, side="right") / N if p >= p10 else (10 / N) * (p / p10) ** b
        return float(min(1.0, max(p, q)))
    CAL = calib()
    for _, nm in BSETS: print(f"[R] calibration {nm:>5}: {CAL[nm][1]} pooled wrong-clock tests, p10 {CAL[nm][2]:.1e}, tail slope {CAL[nm][3]:.3f}, "
                              f"q(1e-2) {pcal(CAL, nm, 1e-2):.2e}, q(1e-4) {pcal(CAL, nm, 1e-4):.2e}, q(1.1e-6) {pcal(CAL, nm, 1.1e-6):.2e}")
    np.savez(os.path.expanduser(f"~/eovsa/d1/R_calib{'_dry' if DRY else ''}.npz"),
             **{f"pw_{nm}": CAL[nm][0] for _, nm in BSETS}, **{f"b_{nm}": CAL[nm][3] for _, nm in BSETS})
    kept = [(n, c, k, pcal(CAL, n, p), f, p) for n, c, k, p, f in kept]          # x[3] = calibrated, x[5] = nominal
    thr = 0.01 / len(kept); Pv = np.array([x[3] for x in kept]); Pn = np.array([x[5] for x in kept])
    print(f"[R] tests counted {len(kept)}; Bonferroni p < {thr:.1e}; CALIBRATED null check p<0.01 {100*np.mean(Pv<0.01):.2f}%  p<1e-3 {100*np.mean(Pv<1e-3):.3f}%"
          f"  (nominal {100*np.mean(Pn<0.01):.2f}% / {100*np.mean(Pn<1e-3):.3f}%)")
    for _, nm in BSETS:                                       # Amendment 3: null check per band set (reporting only)
        Pb = np.array([x[3] for x in kept if x[0] == nm])
        if len(Pb): print(f"    calibrated null check {nm:>5}: {len(Pb)} tests, p<0.01 {100*np.mean(Pb<0.01):.2f}%  p<1e-3 {100*np.mean(Pb<1e-3):.3f}%")
    for x in sorted(kept, key=lambda x: x[3])[:6]: print(f"    {x[0]:>5} GHz {x[1]:4s} k={x[2]:3d} period {24/x[4]:.2f} h  p {x[3]:.1e} (nominal {x[5]:.1e})  {'PASSES' if x[3] < thr else ''}")
    wmin = []
    for si in range(1, len(SC)):                              # leave-one-out on the calibrated scale: clock si is calibrated without itself
        Ci = calib(si); wmin.append(min(pcal(Ci, x[0], x[3]) for x in WT[si]))
    wmin = sorted(wmin); fires = sum(w < thr for w in wmin)
    print(f"[R] leave-one-out calibration (calibrated scale): {fires}/40 wrong clocks fire; lowest {', '.join(f'{w:.1e}' for w in wmin[:3])}")
    if fires > 1: thr = min(thr, wmin[1]); print(f"[R] EMPIRICAL threshold {thr:.1e} (pre-registered rule)")
    # ---- MASKED_CANDIDATE_PREREG.txt (Test 26): true-clock tests removed by the wrong-clock line mask
    LP = {}
    for si in range(1, len(SC)):
        for name, c, k, p, f in tests(R, si):
            if p < 1e-4: LP.setdefault(name, []).append((f, p))
    nmask = 0; flagged = []
    for name, c, k, p, f in tests(R, 0):
        if pcal(CAL, name, p) >= thr or daynotch(f) or name not in LP: continue
        LF = np.array([a for a, b in LP[name]]); LPv = np.array([b for a, b in LP[name]]); near = np.abs(LF - f) < TOL
        if not near.any(): continue
        nmask += 1; lmin = LPv[near].min()
        if p <= 1e-3 * lmin: flagged.append((name, c, k, p, f, lmin))
    print(f"[R] MASKED (Test 26): {nmask} true tests below the threshold ({thr:.1e}) removed by the line mask; masked candidates: {len(flagged)}", flush=True)
    for name, c, k, p, f, lmin in sorted(flagged, key=lambda x: x[3])[:10]:
        print(f"    MASKED CANDIDATE {name:>5} GHz {c:5s} k={k:3d} period {24/f:.2f} h  p {p:.1e}  (masking line p {lmin:.1e})", flush=True)
    lead = min(kept, key=lambda x: x[3])
    EVEN = np.floor(T).astype(np.int64) % 2 == 0          # Amendment 3: interleaved halves (each spans the whole quarter)
    for msk, lab in ((EVEN, "even UT days"), (~EVEN, "odd UT days")):
        Rh = run(Y, msk, np.array([1.0]), {lead[1]: RATE[lead[1]]}); ks = ks_for(lead[1]); i = int(np.flatnonzero(ks == lead[2])[0])
        bset = [b for b, n in BSETS if n == lead[0]][0]; sel = np.isin(BAND, bset); r = Rh[lead[1]][sel, 0, i]
        pn = gdist.sf(np.nansum(r), max(np.sum(np.isfinite(r)),1)); print(f"[R] leading {lead[0]} GHz {lead[1]} k={lead[2]}, {lab}: p {pn:.1e} (nominal; calibration is full-span)")
    SG = np.array([sgn[b] for b in BL])[SID]
    for c in RATE:                                            # Amendment 4: every clock family is injected (~5.1 h bits)
        ks = ks_for(c); kin = int(ks[np.argmin(np.abs(1 / (ks * RATE[c]) - 5.1 / 24))]); ii = int(np.flatnonzero(ks == kin)[0])
        for A in (0.1, 0.3, 1.0, 3.0):
            hits = {n: 0 for _, n in BSETS}
            for tr in range(3):
                ph00 = np.random.default_rng(200 + tr).uniform(0, 1); Yi = Y + A * SG * np.sign(np.sin(2 * np.pi * (kin * BASE[c] + ph00)))
                Ri = run(Yi, None, np.array([1.0]), {c: RATE[c]})
                for bset, n in BSETS:
                    sel = np.isin(BAND, bset); r = Ri[c][sel, 0, ii]; hits[n] += pcal(CAL, n, gdist.sf(np.nansum(r), max(np.sum(np.isfinite(r)), 1))) < thr
            print(f"[R] injection {c} k={kin} ({24/(kin*RATE[c]):.1f} h) {A:.1f} ps: " + ", ".join(f"{n}:{h}/3" for n, h in hits.items()), flush=True)
    print(f"[R] done {time.time()-t0:.0f} s")
if __name__ == "__main__":
    import warnings; warnings.filterwarnings("ignore")
    if "P" in PARTS: part_p()
    if "R" in PARTS: part_r()
    print("DONE")
