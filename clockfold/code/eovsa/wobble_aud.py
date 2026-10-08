#!/usr/bin/env python3
"""EOVSA wobble matched filter and rotation-rate scan, as WOBBLE_SCAN_PREREG.txt (+ Amendments 1-2), Test 18.
A displacement (dl, dm) of the Sun's whole microwave brightness changes every visibility's delay by u dl + v dm (shift
theorem). Parts: C = clock-free antpos convention check (always first); WR = wobble on 8 named rotation clocks (true
synodic + sidereal); WP = wobble on the GOLF p-mode clock (5000 time slides); S = wobble at every frequency 3-18.75 c/d
(200 per-day random-phase surrogates set the family-wise threshold).
DRYRUN=1: WR clocks get a random phase per UT day, WP uses GOLF shifted 1000.3 d, S's "data" is one extra surrogate.
Usage: wobble.py REDDIR PARTS(e.g. C,WR,WP,S) [NPROC]"""
import os, sys, math, time, glob, itertools, numpy as np
from multiprocessing import Pool
from scipy.stats import betaprime, gamma as gdist
from scipy.fft import next_fast_len
RD = sys.argv[1]; PARTS = sys.argv[2].split(","); NPROC = int(sys.argv[3]) if len(sys.argv) > 3 else 32
DRY = os.environ.get("DRYRUN") == "1"
sys.argv = ["fold_norp_pmode.py", os.path.expanduser("~/radio/red"), "8"]; sys.path.insert(0, os.path.expanduser("~/radio"))
import fold_norp_pmode as F
from carrington import L0_deg
JD2010 = 2455197.5; LAT, LON = 37.233170, -118.286953          # EOVSA's own site (eovsa_array)
CANON = ((0, 1, 2), 1, 1)   # Amendment 3: fixed from the files' recorded (u, v): X, Y, Z as stored, H = LST - RA
W_CARR, W_EQ, W_CORE, W_PL = 14.1844, 14.713, 430e-9 * 86400 * 360, 14.114
SYN = {"carr": W_CARR, "eq": W_EQ, "core": W_CORE, "plasma": W_PL}
PMIN, PMAX = 1.28 / 24, 8 / 24; NOTCH = 2.5 / 27; SIDDAY = 0.99727
J = np.concatenate([np.arange(-60, -4), np.arange(5, 61)]); M = 4096
NSLIDE = int(os.environ.get('WOB_NSLIDE', '5000')); NSUR = int(os.environ.get('WOB_NSUR', '200'))   # registered defaults
RAD2MAS = 180 / math.pi * 3600e3
rng0 = np.random.default_rng(11); SC = np.concatenate([[1.0], 1 + rng0.choice([-1, 1], 40) * rng0.uniform(0.015, 0.025, 40)])
G = {}
def log(*a): print(*a, flush=True)

# ---------------- data: raw 60-s delays per series, with segments ----------------
def load():
    scans = []
    for f in sorted(glob.glob(os.path.join(RD, "IDB*.npz"))):
        z = np.load(f)
        if str(z["source"]) != "Sun": continue
        pols = list(z["pols"]) if "pols" in z.files else [-5, -6]
        pi_par = [pols.index(p) for p in (-5, -6)]
        scans.append((z["t10"] - JD2010, [tuple(int(x) for x in b) for b in z["bl"]], z["V"][:, :, pi_par, :], z["fc"], np.array(z["antpos"])))
    fc = scans[0][3]; NS = len(scans); ant = scans[-1][4].reshape(-1, 3); ser, present = {}, {}      # Amendment 3: per-antenna triplets
    for t, bls, V, _, _ in scans:
        for bi, bl in enumerate(bls):
            present[bl] = present.get(bl, 0) + 1
            for pi in range(2):
                for k in range(4):
                    v = V[:, bi, pi, k]; ok = np.isfinite(v) & (np.abs(v) > 0)
                    if ok.sum() < 12: continue
                    ph = np.unwrap(np.angle(v[ok]))
                    if np.std(ph - ph.mean()) < np.radians(30): ser.setdefault((bl, pi, k), []).append((t[ok], np.angle(v[ok])))
    used = {key: sc for key, sc in ser.items() if present[key[0]] >= 0.2 * NS and len(sc) >= 0.5 * present[key[0]]}
    bad_ant = {a for a in range(len(ant)) if np.all(ant[a] == 0.0)}                 # Amendment 3: no position (test input)
    TT, RR, SEG, SID, BAND, BL, POL = [], [], [], [], [], [], []; sg0 = 0; si = 0; ndrop = 0
    for (bl, pi, k), sc in used.items():
        if bl[0] in bad_ant or bl[1] in bad_ant: ndrop += 1; continue
        t = np.concatenate([a for a, b in sc]); ph = np.concatenate([b for a, b in sc]); o = np.argsort(t); t, ph = t[o], ph[o]
        seg = np.concatenate([[0], np.cumsum(np.diff(t) * 86400 > 60)]); u = np.empty_like(ph)
        for s_ in np.unique(seg):
            m = seg == s_; u[m] = np.unwrap(ph[m]) / (2 * np.pi * fc[k] * 1e9) * 1e12            # ps, per-segment offset arbitrary
        b = np.floor(t * 1440).astype(np.int64); key = seg * 10**9 + b
        uk, inv = np.unique(key, return_inverse=True); c = np.bincount(inv); keep = c >= 3
        yb = np.bincount(inv, weights=u)[keep] / c[keep]; tb = ((uk[keep] % 10**9) + 0.5) / 1440; sb = uk[keep] // 10**9
        TT.append(tb); RR.append(yb); SEG.append(sb + sg0); SID.append(np.full(len(tb), si)); sg0 += int(sb.max()) + 1
        BAND.append(k); BL.append(bl); POL.append(pi); si += 1
    T = np.concatenate(TT); o = np.lexsort((T, np.concatenate(SEG)))       # sorted by segment then time
    D = dict(T=T[o], R=np.concatenate(RR)[o], SEG=np.concatenate(SEG)[o], SID=np.concatenate(SID)[o],
             BAND=np.array(BAND), BL=BL, POL=np.array(POL), fc=fc, NS=NS, ant=ant, bad_ant=sorted(bad_ant), ndrop=ndrop)
    return D

# ---------------- detrends at 60 s (vectorised per segment) ----------------
def detrend_quad(T, Y, SEG):
    n = np.bincount(SEG); t0 = np.bincount(SEG, weights=T) / np.maximum(n, 1); x = T - t0[SEG]
    S = [np.bincount(SEG, weights=x**p) for p in range(5)]; B = [np.bincount(SEG, weights=Y * x**p) for p in range(3)]
    A = np.stack([np.stack([S[i + j] for j in range(3)], -1) for i in range(3)], -2)          # (nseg, 3, 3)
    b = np.stack(B, -1); quad = n >= 6
    A[~quad] = np.diag([1.0, 1.0, 1.0]); b[~quad, 1:] = 0; b[~quad, 0] = B[0][~quad] / np.maximum(n[~quad], 1)   # constant only
    A[~quad, 0, 0] = 1.0
    c = np.linalg.solve(A + 1e-30 * np.eye(3), b[..., None])[..., 0]
    return Y - (c[SEG, 0] + c[SEG, 1] * x + c[SEG, 2] * x**2)
def detrend_rm1h(T, Y, SEG):
    key = SEG * 1.0e4 + (T - T.min()); c = np.concatenate([[0], np.cumsum(Y)])
    lo = np.searchsorted(key, key - 1 / 48); hi = np.searchsorted(key, key + 1 / 48, side="right")
    return Y - (c[hi] - c[lo]) / np.maximum(hi - lo, 1)

# ---------------- geometry ----------------
def hour_angle_dec(T):
    from astropy.time import Time
    from astropy.coordinates import get_body, EarthLocation
    import astropy.units as un
    tu, inv = np.unique(T, return_inverse=True); ts = Time(tu + JD2010, format="jd", scale="utc")
    loc = EarthLocation(lat=LAT * un.deg, lon=LON * un.deg, height=1200 * un.m)
    sun = get_body("sun", ts, loc); last = ts.sidereal_time("apparent", longitude=LON * un.deg).rad
    return (last - sun.ra.rad)[inv], sun.dec.rad[inv]
def uv_for(D, H, dec, var):
    perm, sH, sZ = var; A = D["ant"][:, list(perm)].astype(float); A[:, 2] *= sZ
    L = np.array([A[j] - A[i] for i, j in D["BL"]])[D["SID"]]                      # per point, light-ns
    h = sH * H; u = np.sin(h) * L[:, 0] + np.cos(h) * L[:, 1]
    v = -np.sin(dec) * np.cos(h) * L[:, 0] + np.sin(dec) * np.sin(h) * L[:, 1] + np.cos(dec) * L[:, 2]
    return u * 1e3, v * 1e3                                                           # ps per radian of offset

# ---------------- the joint statistic ----------------
def Q_from(Fuy, Fvy, F0, F2):
    """Fuy, Fvy: sum w u y e^{-i theta}; F0 = (uu, uv, vv) zero-frequency sums; F2 = same at 2 theta. Returns Q, params."""
    Cu, Su, Cv, Sv = Fuy.real, -Fuy.imag, Fvy.real, -Fvy.imag
    def cc(i): return 0.5 * (F0[i] + F2[i].real)
    def ss(i): return 0.5 * (F0[i] - F2[i].real)
    def cs(i): return -0.5 * F2[i].imag
    N = np.stack([np.stack([cc(0), cs(0), cc(1), cs(1)], -1), np.stack([cs(0), ss(0), cs(1), ss(1)], -1),
                  np.stack([cc(1), cs(1), cc(2), cs(2)], -1), np.stack([cs(1), ss(1), cs(2), ss(2)], -1)], -2)
    b = np.stack([Cu, Su, Cv, Sv], -1)
    a = np.linalg.solve(N, b[..., None])[..., 0]; return np.einsum("...i,...i->...", a, b), a, N
def amp_mas(a): return np.sqrt((a[..., 0]**2 + a[..., 1]**2 + a[..., 2]**2 + a[..., 3]**2) / 2) * RAD2MAS
def pratio(Qt, Qd):
    n = Qd.shape[-1]; r = Qt / Qd.mean(-1); return betaprime(2, 2 * n).sf(r / n)

def binned_F(phi, mask, arrs):
    ph = phi[mask] - phi[mask].min(); Phi = int(math.floor(ph.max())); keep = ph < Phi; idx = np.floor(ph[keep] * M).astype(np.int64)
    out = [np.fft.rfft(np.bincount(idx, weights=x[mask][keep], minlength=Phi * M)) for x in arrs]; return out, Phi
def clock_Q(phi, ks, mask=None, y=None, want_decoys=True):
    """Q and decoy Q's at harmonics ks of a clock phase phi (cycles)."""
    mask = np.ones(len(phi), bool) if mask is None else mask; y = G["Y"] if y is None else y
    wu, wv = G["w"] * G["u"], G["w"] * G["v"]
    (Fuy, Fvy, Fuu, Fuv, Fvv), Phi = binned_F(phi, mask, [wu * y, wv * y, wu * G["u"], wu * G["v"], wv * G["v"]])
    if Phi < 2: return None
    m = ks * Phi
    def Qat(mm):
        F0 = [Fuu[0].real, Fuv[0].real, Fvv[0].real]; F2 = [Fuu[2 * mm], Fuv[2 * mm], Fvv[2 * mm]]
        return Q_from(Fuy[mm], Fvy[mm], [np.full(mm.shape, x) for x in F0], F2)
    Qt, a, N = Qat(m)
    if not want_decoys: return Qt, None, a, Phi
    idx = m[:, None] + J[None, :]; ok = (idx % Phi != 0) & (idx > 0) & (2 * idx < len(Fuu))
    Qd = np.where(ok, Qat(np.clip(idx, 1, (len(Fuu) - 1) // 2))[0], np.nan)
    return Qt, Qd, a, Phi
def p_of(Qt, Qd):
    out = np.empty(len(Qt))
    for i in range(len(Qt)):
        d = Qd[i][np.isfinite(Qd[i])]; out[i] = betaprime(2, 2 * len(d)).sf(Qt[i] / d.mean() / len(d)) if len(d) >= 20 else np.nan
    return out

# ---------------- Part C: convention check ----------------
def part_c(D, H, dec):
    T, SEG, SID = D["T"], D["SEG"], D["SID"]; R = D["R"]; w = G["w"]; day = np.floor(T).astype(np.int64); dd, dix = np.unique(day, return_inverse=True)
    def demean(x): n = np.bincount(SEG, weights=w); return x - (np.bincount(SEG, weights=w * x) / np.maximum(n, 1e-300))[SEG]
    Rd = demean(R); res = []
    variants = [(p, sH, sZ) for p in itertools.permutations(range(3)) for sH in (1, -1) for sZ in (1, -1)]
    for var in variants:
        u, v = uv_for(D, H, dec, var); ud, vd = demean(u), demean(v)
        S = {k: np.bincount(dix, weights=w * a * b) for k, (a, b) in dict(uu=(ud, ud), uv=(ud, vd), vv=(vd, vd), uR=(ud, Rd), vR=(vd, Rd), RR=(Rd, Rd)).items()}
        det = S["uu"] * S["vv"] - S["uv"]**2; dl = (S["vv"] * S["uR"] - S["uv"] * S["vR"]) / det; dm = (S["uu"] * S["vR"] - S["uv"] * S["uR"]) / det
        chi = S["RR"] - (dl * S["uR"] + dm * S["vR"]); res.append((var, chi, dl, dm))
    tot = np.array([r[1].sum() for r in res]); o = np.argsort(tot); best, second = res[o[0]], res[o[1]]
    margin = np.median(second[1] - best[1])
    log(f"[C] {len(variants)} antpos conventions; days {len(dd)}; best {best[0]} total chi2 {tot[o[0]]:.4g}; next {second[0]} {tot[o[1]]:.4g}; "
        f"median per-day chi2 margin {margin:.1f} (rule: >= 10)")
    for q in o[:4]: log(f"    {res[q][0]}: total chi2 {tot[q]:.6g}")
    off = np.hypot(best[2], best[3]) * RAD2MAS / 1e3
    log(f"[C] daily offset of the emission centroid from the phase centre (best variant): median {np.median(off):.1f} arcsec, IQR {np.percentile(off,25):.1f}-{np.percentile(off,75):.1f}")
    # non-dispersive check: the same per-day fit per band
    u, v = uv_for(D, H, dec, best[0]); ud, vd = demean(u), demean(v); per = []
    for k in range(4):
        mb = np.isin(SID, np.flatnonzero(D["BAND"] == k)); wk = w * mb
        S = {kk: np.bincount(dix, weights=wk * a * b, minlength=len(dd)) for kk, (a, b) in dict(uu=(ud, ud), uv=(ud, vd), vv=(vd, vd), uR=(ud, Rd), vR=(vd, Rd)).items()}
        det = S["uu"] * S["vv"] - S["uv"]**2
        with np.errstate(all="ignore"): per.append(np.stack([(S["vv"] * S["uR"] - S["uv"] * S["vR"]) / det, (S["uu"] * S["vR"] - S["uv"] * S["uR"]) / det], -1))
    P = np.array(per) * RAD2MAS / 1e3; ok = np.all(np.isfinite(P), axis=(0, 2))
    diff = np.sqrt(np.nanmean((P[:, ok] - P[:, ok].mean(0))**2)); spread = np.sqrt(np.nanmean((P[:, ok].mean(0) - P[:, ok].mean(0).mean(0))**2))
    log(f"[C] non-dispersive check: rms band-to-band difference {diff:.1f} arcsec vs day-to-day spread {spread:.1f} arcsec ({ok.sum()} days)")
    return best[0], margin >= 10

# ---------------- Part WR ----------------
RATE = {c: (W - 0.9856) / 360.0 for c, W in SYN.items()}; RATE.update({c + "S": W / 360.0 for c, W in SYN.items()})
def bases(T):
    L0 = L0_deg(T); frac = (-L0 / 360) % 1; phic = frac + np.round(T / 27.2753 - frac)
    B = {c: phic + (W - W_CARR) * T / 360.0 for c, W in SYN.items()}; B.update({c + "S": T * W / 360.0 for c, W in SYN.items()})
    if DRY:
        _, dix = np.unique(np.floor(T).astype(np.int64), return_inverse=True); U = np.random.default_rng(99).uniform(0, 1, dix.max() + 1)[dix]
        B = {c: b + U for c, b in B.items()}
    return B
def ks_for(c): k = np.arange(8, 1001); P_ = 1 / (k * RATE[c]); return k[(P_ >= PMIN) & (P_ <= PMAX)]
def daynotch(f): return f > 0.5 and min(abs(f - round(f)), abs(f - round(f * SIDDAY) / SIDDAY)) < NOTCH
def wr_job(args):
    c, si = args; r = clock_Q(G["B"][c] * SC[si], ks_for(c)); Qt, Qd, a, Phi = r
    return (c, si), (p_of(Qt, Qd), amp_mas(a))
def part_wr(D):
    t0 = time.time(); G["B"] = bases(D["T"])
    with Pool(NPROC) as pool: RES = dict(pool.map(wr_job, [(c, si) for c in RATE for si in range(len(SC))]))
    TOL = 2.0 / (D["T"].max() - D["T"].min())
    def lines(excl):
        L = [];
        for (c, si), (p, _) in RES.items():
            if si == 0 or si == excl: continue
            L += list((ks_for(c) * SC[si] * RATE[c])[p < 1e-4])
        return np.array(L)
    def counted(si, L):
        out = []
        for c in RATE:
            p, amp = RES[(c, si)]; f = ks_for(c) * SC[si] * RATE[c]
            for k, pp, ff, aa in zip(ks_for(c), p, f, amp):
                if not np.isfinite(pp) or daynotch(ff) or (len(L) and np.min(np.abs(L - ff)) < TOL): continue
                out.append((c, int(k), float(pp), float(ff), float(aa)))
        return out
    kept = counted(0, lines(None)); thr = 0.01 / len(kept); Pv = np.array([x[2] for x in kept])
    log(f"[WR] {len(RATE)} clocks, {time.time()-t0:.0f} s; tests counted {len(kept)}; Bonferroni p < {thr:.2e}; null check p<0.01 {100*np.mean(Pv<0.01):.2f}%  p<1e-3 {100*np.mean(Pv<1e-3):.3f}%")
    for x in sorted(kept, key=lambda x: x[2])[:8]:
        log(f"    {x[0]:7s} k={x[1]:4d} period {24/x[3]:5.2f} h  p {x[2]:.1e}  |shift| {x[4]:.2f} mas = {x[4]/1e3*725:.2f} km at the Sun  {'PASSES' if x[2] < thr else ''}")
    wmin = sorted(min([x[2] for x in counted(si, lines(si))] + [1.0]) for si in range(1, len(SC))); fires = sum(w_ < thr for w_ in wmin)
    log(f"[WR] leave-one-out: {fires}/40 wrong clocks fire; lowest {', '.join(f'{w_:.1e}' for w_ in wmin[:3])}")
    if fires > 1: thr = min(thr, wmin[1]); log(f"[WR] EMPIRICAL threshold {thr:.2e} (pre-registered rule)")
    # ---- MASKED_CANDIDATE_PREREG.txt (Test 26): true-clock tests removed by the wrong-clock line mask
    LPL = []
    for (c, si), (p, _) in RES.items():
        if si == 0: continue
        f = ks_for(c) * SC[si] * RATE[c]; sel = p < 1e-4; LPL += list(zip(f[sel], p[sel]))
    LF = np.array([a for a, b in LPL]); LPv = np.array([b for a, b in LPL]); nmask = 0; flagged = []
    for c in RATE:
        p, amp = RES[(c, 0)]; f = ks_for(c) * RATE[c]
        for k, pp, ff, aa in zip(ks_for(c), p, f, amp):
            if not np.isfinite(pp) or pp >= thr or daynotch(ff) or not len(LF): continue
            near = np.abs(LF - ff) < TOL
            if not near.any(): continue
            nmask += 1; lmin = LPv[near].min()
            if pp <= 1e-3 * lmin: flagged.append((c, int(k), float(pp), float(ff), float(aa), float(lmin)))
    log(f"[WR] MASKED (Test 26): {nmask} true tests below the threshold ({thr:.2e}) removed by the line mask; masked candidates: {len(flagged)}")
    for c, k, pp, ff, aa, lmin in sorted(flagged, key=lambda x: x[2])[:10]:
        log(f"    MASKED CANDIDATE {c:7s} k={k:4d} period {24/ff:5.2f} h  p {pp:.1e}  |shift| {aa:.1f} mas  (masking line p {lmin:.1e})")
    lead = min(kept, key=lambda x: x[2]); c_, k_ = lead[0], lead[1]; B = G["B"][c_]; T = D["T"]
    even = np.floor(T).astype(np.int64) % 2 == 0; polXX = D["POL"][D["SID"]] == 0
    for msk, lab in ((even, "even UT days"), (~even, "odd UT days"), (polXX, "XX"), (~polXX, "YY")):
        r = clock_Q(B, np.array([k_]), msk); log(f"[WR] leading {c_} k={k_}, {lab}: p {p_of(r[0], r[1])[0]:.1e}, |shift| {amp_mas(r[2])[0]:.2f} mas")
    ests = []
    for k in range(4):
        r = clock_Q(B, np.array([k_]), np.isin(D["SID"], np.flatnonzero(D["BAND"] == k)))
        if r is None: continue
        s2 = np.nanmean(r[1][0]) / 4.0; ests.append((r[2][0], np.linalg.inv(r[3] if False else _N_of(B, k_, D, k)) * s2))
    if len(ests) >= 2:
        W_ = sum(np.linalg.inv(C) for a, C in ests); mu = np.linalg.solve(W_, sum(np.linalg.inv(C) @ a for a, C in ests))
        chi = sum((a - mu) @ np.linalg.inv(C) @ (a - mu) for a, C in ests); dof = 4 * (len(ests) - 1)
        log(f"[WR] leading test per band (mas): " + ", ".join(f"{D['fc'][k]:.1f} GHz {amp_mas(a):.2f}" for k, (a, C) in enumerate(ests)) +
            f"; non-dispersive chi2 {chi:.1f} / {dof} dof, p {gdist.sf(chi / 2, dof / 2):.2g}")
    return thr
def _N_of(B, k_, D, band):
    mask = np.isin(D["SID"], np.flatnonzero(D["BAND"] == band)); wu, wv = G["w"] * G["u"], G["w"] * G["v"]
    (Fuy, Fvy, Fuu, Fuv, Fvv), Phi = binned_F(B, mask, [wu * G["Y"], wv * G["Y"], wu * G["u"], wu * G["v"], wv * G["v"]])
    m = np.array([k_ * Phi]); _, _, N = Q_from(Fuy[m], Fvy[m], [np.full(1, Fuu[0].real), np.full(1, Fuv[0].real), np.full(1, Fvv[0].real)], [Fuu[2 * m], Fuv[2 * m], Fvv[2 * m]])
    return N[0]

# ---------------- Part WP ----------------
def pm_Q(psi, valid, y, ks):
    wu, wv = G["w"] * G["u"] * valid, G["w"] * G["v"] * valid; out = []
    F0 = [np.sum(wu * G["u"]), np.sum(wu * G["v"]), np.sum(wv * G["v"])]
    for k in ks:
        e1 = np.exp(-2j * np.pi * psi / k); e2 = e1 * e1
        Q, a, _ = Q_from(np.sum(wu * y * e1), np.sum(wv * y * e1), F0, [np.sum(wu * G["u"] * e2), np.sum(wu * G["v"] * e2), np.sum(wv * G["v"] * e2)])
        out.append(float(Q))
    return np.array(out)
def golf_psi(ts):
    idx = np.clip(np.round((ts - G["tg"][0]) * 86400 / F.DTG).astype(np.int64), 0, len(G["tg"]) - 1)
    inr = (ts >= G["tg"][0]) & (ts <= G["tg"][-1]); return np.interp(ts, G["tg"], G["phm"]), inr & ~G["gp"][idx]
def wp_slide(d):
    psi, val = golf_psi(G["T"] + d); cov = np.bincount(G["SID"], weights=val.astype(float)) / np.bincount(G["SID"])
    if cov.min() < 0.8: return None
    return pm_Q(psi, val, G["Y"], range(1, 7))
def part_wp(D):
    t0 = time.time(); tg, phm, gapm = F.golf_full("MEAN"); _, _, g1 = F.golf_full("PM1"); _, _, g2 = F.golf_full("PM2")
    G.update(tg=tg, phm=phm, gp=gapm | g1 | g2)
    psi, val = golf_psi(D["T"] + (1000.3 if DRY else 0.0)); true = pm_Q(psi, val, G["Y"], range(1, 7))
    rs = np.random.default_rng(23); shifts = rs.uniform(1, 912, 12000) * rs.choice([-1, 1], 12000); sl = []
    with Pool(NPROC) as pool:
        for s_ in pool.imap(wp_slide, shifts, chunksize=10):
            if s_ is not None: sl.append(s_)
            if len(sl) >= NSLIDE: break
    sl = np.array(sl); THR = 0.01 / 5
    log(f"[WP] {len(sl)} slides ({time.time()-t0:.0f} s){' [DRYRUN: GOLF shifted 1000.3 d]' if DRY else ''}; threshold rank p < {THR:.1e}")
    for i, k in enumerate(range(1, 7)):
        p = (1 + np.sum(sl[:, i] >= true[i])) / (1 + len(sl))
        log(f"    k={k} bit ~{k*5.2:4.1f} min  Q/<Q_slides> {true[i]/sl[:, i].mean():5.2f}  rank p {p:.1e}  {'(not counted)' if k == 1 else ('PASSES' if p < THR else '')}")
    return sl, THR

# ---------------- Part S ----------------
def s_arrays(T, y, shift=None):
    t = T if shift is None else T + shift; g = np.round((t - G["S_t0"]) * 1440).astype(np.int64)
    wu, wv = G["w"] * G["u"], G["w"] * G["v"]; n = G["S_NF"]
    return [np.fft.rfft(np.bincount(g, weights=x, minlength=n)[:n]) for x in (wu * y, wv * y, wu * G["u"], wu * G["v"], wv * G["v"])]
def s_Q(FF, m):
    Fuy, Fvy, Fuu, Fuv, Fvv = FF; F0 = [np.full(m.shape, Fuu[0].real), np.full(m.shape, Fuv[0].real), np.full(m.shape, Fvv[0].real)]
    return Q_from(Fuy[m], Fvy[m], F0, [Fuu[2 * m], Fuv[2 * m], Fvv[2 * m]])
def s_pvals(FF):
    m = G["S_m"]; Qt, a, _ = s_Q(FF, m); dj = 2 * np.concatenate([np.arange(-60, -4), np.arange(5, 61)])
    Qd = s_Q(FF, np.clip(m[:, None] + dj[None, :], 1, None))[0]; return pratio(Qt, Qd), amp_mas(a)
def day_shift(T, seed):
    _, dix = np.unique(np.floor(T).astype(np.int64), return_inverse=True); return np.random.default_rng(seed).uniform(0, 1, dix.max() + 1)[dix]
def s_sur(seed): return s_pvals(s_arrays(G["T"], G["Y"], day_shift(G["T"], seed)))[0].min()
def part_s(D):
    t0 = time.time(); T = D["T"]; G["S_t0"] = T.min() - 0.5
    span = T.max() - T.min(); G["S_NF"] = next_fast_len(int(2 * (span + 2) * 1440)); df = 1440.0 / G["S_NF"]
    f = np.arange(G["S_NF"] // 2 + 1) * df; band = (f >= 3.0) & (f <= 18.75)
    notch = np.array([daynotch(x) for x in f]); G["S_m"] = np.flatnonzero(band & ~notch)
    FF = s_arrays(T, G["Y"], day_shift(T, 12345) if DRY else None); p, amp = s_pvals(FF)
    with Pool(NPROC) as pool: mins = np.array(pool.map(s_sur, range(1000, 1000 + NSUR)))
    thr = np.percentile(mins, 1)
    log(f"[S] {len(G['S_m'])} frequencies, step {df:.5f} c/d (1/(2T) = {1/(2*span):.5f}); {NSUR} surrogates ({time.time()-t0:.0f} s)"
        f"{' [DRYRUN: data = one extra surrogate]' if DRY else ''}; family-wise threshold (1st pct of surrogate min p) {thr:.2e}")
    log(f"[S] null check p<0.01 {100*np.mean(p<0.01):.2f}%  p<1e-3 {100*np.mean(p<1e-3):.3f}%; surrogate min p median {np.median(mins):.1e}")
    for i in np.argsort(p)[:8]:
        fr = f[G["S_m"][i]]; rates = [f"{c} k={round(fr/RATE[c])}" for c in RATE if abs(fr / RATE[c] - round(fr / RATE[c])) * RATE[c] < df]
        log(f"    f {fr:7.4f} c/d (period {24/fr:5.2f} h)  p {p[i]:.1e}  |shift| {amp[i]:.2f} mas  {'PASSES' if p[i] < thr else ''}  matches: {', '.join(rates) or '-'}")
    return thr

# ---------------- injections ----------------
def inj_delay(D, phase_cycles, eps_mas, seed):
    r = np.random.default_rng(seed); ang = r.uniform(0, 2 * np.pi); ph0 = r.uniform(0, 1)
    sq = np.sign(np.sin(2 * np.pi * (phase_cycles + ph0))); d = eps_mas / RAD2MAS
    return sq * (G["u"] * d * math.cos(ang) + G["v"] * d * math.sin(ang))
def signblind_p(Yi, c, k, D):
    sys.argv = ["eovsa_scale.py", RD, os.path.expanduser("~/radio/red"), "R"]; sys.path.insert(0, os.path.expanduser("~/eovsa")); import eovsa_scale as E
    jobs = [(Yi[D["SID"] == s], G["B"][c][D["SID"] == s], np.array([k]), np.array([1.0])) for s in range(len(D["BAND"]))]
    r = np.array([E.r_series(j)[0, 0] for j in jobs]); ok = np.isfinite(r); return gdist.sf(np.sum(r[ok]), ok.sum())
def inj_wr(args):
    c, k, eps, tr = args; D = G["D"]; Yi = detrend_quad(D["T"], D["R"] + inj_delay(D, k * G["B"][c], eps, 500 + tr), D["SEG"])
    r = clock_Q(G["B"][c], np.array([k]), y=Yi); return (c, k, eps), (p_of(r[0], r[1])[0] < G["thrWR"], signblind_p(Yi, c, k, D) < 1.1e-6)

if __name__ == "__main__":
    import warnings; warnings.filterwarnings("ignore"); t00 = time.time()
    D = load(); G["D"] = D; T = D["T"]
    log(f"series {len(D['BAND'])} (per band {[int((D['BAND']==k).sum()) for k in range(4)]}), {len(T)} 60-s bins, {D['NS']} solar scans; "
        f"antennas excluded (incomplete positions) {D['bad_ant']} -> {D['ndrop']} series dropped{'  [DRYRUN]' if DRY else ''}")
    H, dec = hour_angle_dec(T)
    Yq = detrend_quad(T, D["R"], D["SEG"]); sd = np.array([1.4826 * np.median(np.abs(Yq[D["SID"] == s] - np.median(Yq[D["SID"] == s]))) for s in range(len(D["BAND"]))])
    G["w"] = (1 / sd**2)[D["SID"]]; G["T"], G["SID"] = T, D["SID"]
    var, okc = part_c(D, H, dec)                                   # Amendment 3: reported as information, not a gate
    log(f"[C] convention used: {CANON} (fixed from the files' recorded (u, v)); the per-day fit's own best was {var}")
    G["u"], G["v"] = uv_for(D, H, dec, CANON)
    log(f"[C] projected baselines: median |(u,v)| {np.median(np.hypot(G['u'], G['v']))/1e3:.0f} ns = {np.median(np.hypot(G['u'], G['v']))/1e3*0.2998:.0f} m")
    if "WR" in PARTS:
        G["Y"] = Yq; G["thrWR"] = part_wr(D)
        jobs = [(c, (ks_for(c)[np.argmin(np.abs(24 / (ks_for(c) * RATE[c]) - 5.1))]), eps, tr) for c in RATE for eps in (10, 30, 100, 300, 1000, 3000) for tr in range(5)]
        jobs = [(c, int(k), e, t) for c, k, e, t in jobs]
        with Pool(min(NPROC, 16)) as pool: res = pool.map(inj_wr, jobs)
        agg = {}
        for key, (h1, h2) in res: a = agg.setdefault(key, [0, 0]); a[0] += h1; a[1] += h2
        for (c, k, eps), (h1, h2) in sorted(agg.items(), key=lambda x: (x[0][0], x[0][2])):
            log(f"[WR] injection {c:7s} k={k:4d} ({24/(k*RATE[c]):.1f} h) {eps:>2} mas ({eps/1e3*725:.2f} km): wobble filter {h1}/5, sign-blind scale-up statistic {h2}/5")
    if "WP" in PARTS:
        G["Y"] = detrend_rm1h(T, D["R"], D["SEG"]); sl, THR = part_wp(D)
        psi, val = golf_psi(T + (1000.3 if DRY else 0.0))
        for eps in (10, 30, 100, 300, 1000, 3000):
            hit = 0
            for tr in range(5):
                Yi = detrend_rm1h(T, D["R"] + inj_delay(D, psi / 4, eps, 700 + tr), D["SEG"]); q = pm_Q(psi, val, Yi, [4])[0]
                hit += (1 + np.sum(sl[:, 3] >= q)) / (1 + len(sl)) < THR
            log(f"[WP] injection k=4 (~21 min) {eps:>2} mas ({eps/1e3*725:.2f} km): recovered {hit}/5")
    if "S" in PARTS:
        G["Y"] = Yq; thrS = part_s(D)
        shD = day_shift(T, 12345) if DRY else np.zeros(len(T))            # DRYRUN: inject in the surrogate's own time frame
        L0 = L0_deg(T + shD); fr_ = (-L0 / 360) % 1; carr_true = fr_ + np.round((T + shD) / 27.2753 - fr_)
        for eps in (10, 30, 100, 300, 1000, 3000):
            hit = 0
            for tr in range(5):
                Yi = detrend_quad(T, D["R"] + inj_delay(D, 128 * carr_true, eps, 900 + tr), D["SEG"])
                FF = s_arrays(T, Yi, shD if DRY else None); p, _ = s_pvals(FF)
                f0 = 128 * RATE["carr"]; fm = G["S_m"] * 1440.0 / G["S_NF"]; near = np.abs(fm - f0) < 2 * 1440.0 / G["S_NF"]
                hit += bool(near.any()) and p[near].min() < thrS
            log(f"[S] injection carr k=128 (5.1 h) {eps:>2} mas ({eps/1e3*725:.2f} km): recovered {hit}/5")
    log(f"DONE {time.time()-t00:.0f} s")
