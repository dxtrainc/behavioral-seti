#!/usr/bin/env python3
"""d9.py -- D9 (D9_PREREG.txt + Amendments 1-2): solar-neutrino rates against surface activity (Part A) and on the
solar rotation clocks (Part B). Time base T = days since 2010-01-01 00:00 UTC.

  d9.py prep                          -> d9_series.npz (clock-free) + runs/prep.txt (positive control)
  d9.py A [--dry] [--inject]          -> runs/{dry,reg}_A.txt   (inject -> runs/inj_A.txt)
  d9.py B [--dry] [--inject]          -> runs/{dry,reg}_B.txt   (inject -> runs/inj_B.txt)

Every neutrino amplitude is a FRACTION of the rate (y = rate / model - 1), never a logarithm.
"""
import datetime as dt, math, os, sys, time
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
sys.path.insert(0, os.path.expanduser("~/radio"))
E2010 = dt.datetime(2010, 1, 1, tzinfo=dt.timezone.utc)
BX_EPOCH = (dt.date(2011, 12, 11) - dt.date(2010, 1, 1)).days            # 709
NSURR = 20000; NSURR_INJ = 2000; ALPHA = 0.01
LAGS = np.arange(-60, 61); A2_LAGS = np.array([-730, -365, 0, 365, 730])
THR_A = ALPHA / 9                                                           # 1.11e-3
EPS = [1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1]
NPROC = int(os.environ.get("D9_NPROC", "12"))
os.makedirs("runs", exist_ok=True)


def say(f, s):
    print(s, flush=True); f.write(s + "\n"); f.flush()


# =============================================================== prep (clock-free)
def prep():
    from sunpy.coordinates import sun
    from astropy.time import Time
    log = open("runs/prep.txt", "w")
    # ---- SK (column 8 = flux x R^2, i.e. at 1 AU) ----
    sk = np.loadtxt("data/sk_soltimevar_5804d.txt", comments="#")
    u0 = E2010.timestamp()
    tm = (sk[:, 0] - u0) / 86400; ts = (sk[:, 0] - sk[:, 1] - u0) / 86400; te = (sk[:, 0] + sk[:, 2] - u0) / 86400
    fl = sk[:, 7]; er = 0.5 * (sk[:, 8] + sk[:, 9])
    # ---- BX (8-h 7Be rate, collaboration trend; eccentricity factor from the ephemeris) ----
    b = np.loadtxt("data/Eccentricity_Data_Fig8.txt", comments="#")
    tb = BX_EPOCH + b[:, 0]; rate, sig, trend = b[:, 1], b[:, 2], b[:, 3]
    from astropy import units as u
    r = sun.earth_distance(Time("2010-01-01T00:00:00", scale="utc") + tb * u.day).to_value("AU")
    inv = 1 / r**2; E = inv / inv.mean()
    # positive control: annual amplitude of rate/trend - 1 vs the ephemeris E - 1, same weighted fit
    def annual(y, w, t):
        X = np.stack([np.ones_like(t), np.cos(2 * np.pi * t / 365.2564), np.sin(2 * np.pi * t / 365.2564)], 1)
        c = np.linalg.solve((X * w[:, None]).T @ X, (X * w[:, None]).T @ y); return math.hypot(c[1], c[2]), c
    w0 = (trend / sig)**2
    a_obs, c_obs = annual(rate / trend - 1, w0, tb); a_eph, c_eph = annual(E - 1, w0, tb)
    ph = lambda c: (math.degrees(math.atan2(c[2], c[1])) % 360) / 360 * 365.2564
    say(log, "D9 prep %s" % dt.datetime.now().strftime("%F %T"))
    say(log, "SK: %d bins, T %.1f..%.1f; BX: %d bins, T %.2f..%.2f (epoch 2011-12-11)" % (len(fl), ts.min(), te.max(), len(rate), tb.min(), tb.max()))
    say(log, "POSITIVE CONTROL (Amendment 1b): BX annual amplitude of rate/trend - 1 = %.4f (max at day-of-cycle %.0f); "
             "ephemeris 1/r^2 amplitude = %.4f (max at %.0f); ratio %.2f" % (a_obs, ph(c_obs), a_eph, ph(c_eph), a_obs / a_eph))
    # ---- indices, daily on integer T days, log10 ----
    def daily(T, v):
        d = np.floor(T).astype(np.int64); ok = np.isfinite(v) & (v > 0); d, v = d[ok], v[ok]
        u, inv_ = np.unique(d, return_inverse=True); s = np.bincount(inv_, v); n = np.bincount(inv_)
        return u, np.log10(s / n)
    f = np.genfromtxt("data/f107.csv", delimiter=",", skip_header=1)
    dF, F = daily(f[:, 0] - 2455197.5, f[:, 2])                              # adjusted flux (1 AU)
    l = np.genfromtxt("data/lya_composite.csv", delimiter=",", skip_header=1)
    dL, L = daily(l[:, 0] - 22994.5, l[:, 1])
    def xrs(fn, col):
        out = {}
        for ln in open(fn):
            p = ln.strip().split(",")
            if not p[0][:1].isdigit(): continue
            if p[col] in ("1.000000e-09", "1.000000e-08"): continue           # Amendment 1a: fill values
            try: v = float(p[col])
            except ValueError: continue
            if v > 0: out[(dt.date.fromisoformat(p[0]) - dt.date(2010, 1, 1)).days] = v
        return out
    xo = xrs("data/goes_xray_bg.csv", 1)                                     # Amendment 5: older record only, no splice
    dX = np.array(sorted(xo)); X = np.log10(np.array([xo[k] for k in dX]))
    np.savez("d9_series.npz", sk_tm=tm, sk_ts=ts, sk_te=te, sk_fl=fl, sk_er=er,
             bx_t=tb, bx_rate=rate, bx_sig=sig, bx_trend=trend, bx_E=E,
             dF=dF, F=F, dL=dL, L=L, dX=dX, X=X)
    for nm, d in (("F10.7", dF), ("Ly-a", dL), ("XRS bg", dX)):
        say(log, "index %-7s %d days, T %d..%d" % (nm, len(d), d.min(), d.max()))
    say(log, "wrote d9_series.npz")


# =============================================================== series helpers
Z = None
def load():
    global Z
    if Z is None: Z = dict(np.load("d9_series.npz"))
    return Z

def sk_y(fl_scale=None):
    z = load(); fl = z["sk_fl"] * (1 if fl_scale is None else fl_scale); er = z["sk_er"]
    w = 1 / er**2; mu = np.sum(w * fl) / np.sum(w)
    return z["sk_tm"], z["sk_ts"], z["sk_te"], fl / mu - 1, er / mu

def bx_y(rate_scale=None):
    z = load(); rate = z["bx_rate"] * (1 if rate_scale is None else rate_scale)
    den = z["bx_trend"] * z["bx_E"]
    return z["bx_t"], rate / den - 1, z["bx_sig"] / den

def bx_daily(t, y, s):
    d = np.floor(t).astype(np.int64); w = 1 / s**2
    u, inv = np.unique(d, return_inverse=True)
    n = np.bincount(inv); sw = np.bincount(inv, w); swy = np.bincount(inv, w * y)
    ok = n >= 2
    return u[ok].astype(float), (u[ok] + 1).astype(float), (swy / sw)[ok], (1 / np.sqrt(sw))[ok]

def index(name):
    z = load(); return {"F10.7": (z["dF"], z["F"]), "Ly-a": (z["dL"], z["L"]), "XRS": (z["dX"], z["X"])}[name]


# =============================================================== Part A
def wrun_highpass(t, y, s, half=40.5):
    """y minus its inverse-variance-weighted running mean over bins with centres within +-half days"""
    w = 1 / s**2; o = np.argsort(t); t2, y2, w2 = t[o], y[o], w[o]
    cw = np.concatenate([[0], np.cumsum(w2)]); cwy = np.concatenate([[0], np.cumsum(w2 * y2)])
    lo = np.searchsorted(t2, t2 - half, "left"); hi = np.searchsorted(t2, t2 + half, "right")
    m = (cwy[hi] - cwy[lo]) / (cw[hi] - cw[lo]); out = np.empty_like(y); out[o] = y2 - m; return out

def grid(dd, v, lo, hi):
    """daily values on the contiguous grid lo..hi-1 (NaN where missing)"""
    g = np.full(hi - lo, np.nan); m = (dd >= lo) & (dd < hi); g[(dd[m] - lo).astype(int)] = v[m]; return g

def day_highpass(g, W=81, minn=41):
    ok = np.isfinite(g); x = np.where(ok, g, 0.0)
    c = np.concatenate([[0], np.cumsum(x)]); n = np.concatenate([[0], np.cumsum(ok)])
    i = np.arange(len(g)); lo = np.clip(i - W // 2, 0, len(g)); hi = np.clip(i + W // 2 + 1, 0, len(g))
    cnt = n[hi] - n[lo]; m = np.where(cnt >= minn, (c[hi] - c[lo]) / np.maximum(cnt, 1), np.nan)
    return np.where(ok, g - m, np.nan)

def wcorr(y, w, x):
    """weighted Pearson along the last axis; x may hold NaN (bin without index days)"""
    ok = np.isfinite(x); ww = np.where(ok, w, 0.0); xx = np.where(ok, x, 0.0)
    sw = ww.sum(-1, keepdims=True)
    my = (ww * y).sum(-1, keepdims=True) / sw; mx = (ww * xx).sum(-1, keepdims=True) / sw
    dy = np.where(ok, y - my, 0.0); dx = np.where(ok, xx - mx, 0.0)
    return (ww * dy * dx).sum(-1) / np.sqrt((ww * dy * dy).sum(-1) * (ww * dx * dx).sum(-1))

def binmean(g, A, B):
    ok = np.isfinite(g); c = np.concatenate([[0], np.cumsum(np.where(ok, g, 0.0))]); n = np.concatenate([[0], np.cumsum(ok)])
    cnt = n[B] - n[A]; return np.where(cnt > 0, (c[B] - c[A]) / np.maximum(cnt, 1), np.nan)

def zinj(g, a, b, G0, L0):
    """standardised bin-mean of daily grid g at lag L0 (the injection template); bins without index days get 0"""
    A = np.floor(a).astype(int) - G0 - L0; B = np.maximum(np.floor(b).astype(int) - G0, np.floor(a).astype(int) - G0 + 1) - L0
    x = binmean(g, A, B); m = np.isfinite(x); x = (x - x[m].mean()) / x[m].std(); return np.where(m, x, 0.0)

class Family:
    """one (band, experiment, index) family: bins [a, b) in T days, weights w, neutrino residual y, daily index g on
    [G0, G0 + len(g)); lags shift the index; surrogates roll g circularly."""
    def __init__(self, name, a, b, y, w, g, G0, lags, null="shift"):
        self.name, self.y, self.w, self.g, self.G0, self.lags, self.null = name, y, w, g, G0, lags, null
        A = np.floor(a).astype(int) - G0; B = np.maximum(np.floor(b).astype(int) - G0, A + 1)
        self.A = A[None, :] - lags[:, None]; self.B = B[None, :] - lags[:, None]
        assert self.A.min() >= 0 and self.B.max() <= len(g), name
    def r(self, g):
        return wcorr(self.y[None, :], self.w[None, :], binmean(g, self.A, self.B))
    def surr(self, nsurr, seed):
        rng = np.random.default_rng(seed); L = len(self.g); out = np.empty((nsurr, len(self.lags)))
        if self.null == "perm":                                                 # Amendment 5: A2, permute SK years
            X = binmean(self.g, self.A, self.B)
            for i in range(nsurr):
                o = rng.permutation(len(self.y)); out[i] = wcorr(self.y[o][None, :], self.w[o][None, :], X)
            return out
        for i in range(nsurr): out[i] = self.r(np.roll(self.g, int(rng.integers(730, L - 730))))
        return out

def families(mode="reg", seed=0, inj=None):
    """build the 9 families; mode 'dry' permutes the neutrino series in 365.25-d blocks; inj = (eps, fam_name, L0)"""
    rng = np.random.default_rng(seed)
    fams = []
    sk_t, sk_a, sk_b, sk_yv, sk_s = sk_y()
    bt, by, bs = bx_y()
    da, db, dy, ds = bx_daily(bt, by, bs)
    def permute(t_a, t_b, yv, sv):
        t0 = t_a.min(); blk = np.floor((t_a - t0) / 365.25).astype(int); nb = blk.max()
        full = np.arange(nb)                                                   # the last, partial block stays
        perm = rng.permutation(full); shift = np.zeros(nb + 1); shift[:nb] = (perm - full) * 365.25
        d = shift[blk]; return t_a + d, t_b + d, yv, sv
    for exp in ("SK", "BX"):
        if exp == "SK": a, b, yv, sv, tc = sk_a, sk_b, sk_yv, sk_s, sk_t
        else: a, b, yv, sv = da, db, dy, ds; tc = 0.5 * (a + b)
        if mode == "dry":
            a, b, yv, sv = permute(a, b, yv, sv); tc = 0.5 * (a + b)
        for nm in ("F10.7", "Ly-a", "XRS"):
            dd, vv = index(nm)
            lo = int(np.floor(a.min())) - 60 - 400; hi = int(np.ceil(b.max())) + 60 + 400
            graw = grid(dd, vv, lo, hi); ghp = day_highpass(graw)
            y1 = wrun_highpass(tc, yv, sv)
            if inj is not None and inj[1] == "A1 %s %s" % (exp, nm):
                eps, _, L0 = inj; xz = zinj(ghp, a, b, lo, L0)
                y1 = wrun_highpass(tc, (1 + yv) * (1 + eps * xz) - 1, sv)        # into the rate, before the high-pass
            fams.append(Family("A1 %s %s" % (exp, nm), a, b, y1, 1 / sv**2, ghp, lo, LAGS))
    # A2: SK yearly blocks from 1996-05-30
    a, b, yv, sv, tc = sk_a, sk_b, sk_yv, sk_s, sk_t
    if mode == "dry": a, b, yv, sv = permute(a, b, yv, sv); tc = 0.5 * (a + b)
    T0 = (dt.date(1996, 5, 30) - dt.date(2010, 1, 1)).days
    blk = np.floor((tc - T0) / 365.25).astype(int); nb = blk.max() + 1
    cntb = np.bincount(blk, minlength=nb); good = np.where(cntb >= 20)[0]
    wv = 1 / sv**2; Yb = (np.bincount(blk, wv * yv, nb) / np.bincount(blk, wv, nb))[good]; Wb = np.bincount(blk, wv, nb)[good]
    ba = T0 + good * 365.25; bb = ba + 365.25
    for nm in ("F10.7", "Ly-a", "XRS"):
        dd, vv = index(nm); lo = int(np.floor(ba.min())) - 730 - 400; hi = int(np.ceil(bb.max())) + 730 + 400
        graw = grid(dd, vv, lo, hi); y2 = Yb.copy()
        if inj is not None and inj[1] == "A2 SK %s" % nm:
            eps, _, L0 = inj; xz = zinj(graw, ba, bb, lo, L0); y2 = (1 + y2) * (1 + eps * xz) - 1
        fams.append(Family("A2 SK %s" % nm, ba, bb, y2, Wb, graw, lo, A2_LAGS, null="perm"))
    return fams

def fam_job(args):
    mode, seed, fi, nsurr, inj = args
    f = families(mode, seed, inj)[fi]; obs = f.r(f.g); S = f.surr(nsurr, 1000003 * seed + 7919 * fi + 17)
    pfam = (1 + np.sum(np.max(np.abs(S), 1) >= np.max(np.abs(obs)))) / (nsurr + 1)
    ppt = (1 + np.sum(np.abs(S) >= np.abs(obs)[None, :], 0)) / (nsurr + 1)
    return fi, f.name, obs, pfam, ppt

def part_A(dry, inject):
    tag = "dry" if dry else "reg"
    if inject: return inject_A()
    log = open("runs/%s_A.txt" % tag, "w"); t0 = time.time()
    reals = range(1, 21) if dry else [0]
    say(log, "D9 Part A %s  %s  surrogates %d per family, max-statistic over lags; family threshold %.3g (0.01/9)" % (tag, dt.datetime.now().strftime("%F %T"), NSURR, THR_A))
    jobs = [("dry" if dry else "reg", s, fi, NSURR, None) for s in reals for fi in range(9)]
    with Pool(NPROC) as pool: res = pool.map(fam_job, jobs)
    allp = []
    for (mode, s, fi, _, _), (fi2, name, obs, pfam, ppt) in zip(jobs, res):
        L = LAGS if name.startswith("A1") else A2_LAGS; i = int(np.argmax(np.abs(obs)))
        allp.append(pfam)
        say(log, "%s%-16s family p %.5f  max|r| %.4f at lag %+d d (pointwise p %.4g)%s" % (
            ("real %2d  " % s) if dry else "", name, pfam, abs(obs[i]), L[i], ppt[i], "  PASSES" if pfam < THR_A else ""))
    allp = np.array(allp)
    if dry:
        from scipy.stats import kstest
        ks = kstest(allp, "uniform").pvalue; nb = int((allp < THR_A).sum())
        gate = (nb == 0) and ks > 0.01
        say(log, "DRY GATE: %d of %d dry family p below %.3g; KS vs uniform p = %.3f; fraction < 0.05: %.3f -> %s" % (
            nb, len(allp), THR_A, ks, np.mean(allp < 0.05), "PASSED" if gate else "FAILED"))
    else:
        say(log, "REGISTERED: %d of 9 families pass (threshold %.3g); best family p %.5f" % (int((allp < THR_A).sum()), THR_A, allp.min()))
    say(log, "DONE %s Part A in %.0f s" % (tag, time.time() - t0))

def inject_A():
    log = open("runs/inj_A.txt", "w"); rng = np.random.default_rng(20261018)
    names = [f.name for f in families("reg", 0)]
    say(log, "D9 Part A injections: rate x (1 + eps z(t - L0)), 5 random L0 per (family, eps); %d surrogates per trial "
             "(p resolution %.1e < threshold %.3g); recovered = family p < threshold in 5 of 5" % (NSURR_INJ, 1 / (NSURR_INJ + 1), THR_A))
    for fi, nm in enumerate(names):
        lagset = LAGS if nm.startswith("A1") else A2_LAGS
        for eps in EPS:
            L0s = rng.choice(lagset, 5); jobs = [("reg", 0, fi, NSURR_INJ, (eps, nm, int(L0))) for L0 in L0s]
            with Pool(NPROC) as pool: res = pool.map(fam_job, jobs)
            ps = [r[3] for r in res]; ok = sum(p < THR_A for p in ps)
            say(log, "%-16s eps %.0e: %d/5 recovered (p %s)" % (nm, eps, ok, " ".join("%.1e" % p for p in ps)))
            if ok == 5: break
    say(log, "DONE")


# =============================================================== Part B
import clocks_true as CT
from carrington import L0_deg
SC = np.concatenate([[1.0], 1 + np.random.default_rng(11).choice([-1, 1], 40) * np.random.default_rng(12).uniform(0.015, 0.025, 40)])
JS = np.array([j for j in range(-60, 61) if abs(j) >= 5])

def clocks(t, dry, rng):
    L0 = L0_deg(t); frac = (-L0 / 360.0) % 1.0; phic = frac + np.round(t / 27.2753 - frac)
    B = CT.bases(t, phic - phic[0])
    if dry:
        d = np.floor(t).astype(np.int64)
        for c in B:
            u = rng.uniform(0, 1, d.max() - d.min() + 1); B[c] = B[c] + u[d - d.min()]
    return B

def ks_for(c, pmin, pmax):
    r = CT.RATE[c]; return np.arange(max(1, math.ceil(1 / (pmax * r))), math.floor(1 / (pmin * r)) + 1)

def harm_p(y, w, base, tau, k):
    """p for harmonic k of a clock with (unwrapped) phase base, against decoys j/T; returns (p, power ratio)"""
    arg0 = 2 * np.pi * k * base
    def power(extra):
        a = arg0[None, :] + 2 * np.pi * extra[:, None] * tau[None, :]
        C, S = np.cos(a), np.sin(a); sw = w.sum()
        C = C - (C * w).sum(1, keepdims=True) / sw; S = S - (S * w).sum(1, keepdims=True) / sw
        yy = y - (w * y).sum() / sw
        cc = (w * C * C).sum(1); ss = (w * S * S).sum(1); cs = (w * C * S).sum(1)
        yc = (w * yy * C).sum(1); ys = (w * yy * S).sum(1); det = cc * ss - cs * cs
        a_ = (yc * ss - ys * cs) / det; b_ = (ys * cc - yc * cs) / det
        return a_ * a_ + b_ * b_
    P0 = power(np.array([0.0]))[0]; Pd = power(JS.astype(float)); n = len(JS); r = P0 / Pd.mean()
    return (1 + r / n) ** (-n), math.sqrt(P0)

def B_series(exp, inj=None):
    if exp == "SK":
        tm, ts, te, yv, sv = sk_y()
        if inj is not None: _, _, _, yv, sv = sk_y(inj)
        return tm, yv, 1 / sv**2, (13.0, 30.0)
    t, yv, sv = bx_y(inj)
    return t, yv, 1 / sv**2, (1.0, 13.7)

def B_job(args):
    exp, dry, seed, ci, inj_scale = args
    t, y, w, (pmin, pmax) = B_series(exp, inj_scale)
    rng = np.random.default_rng(seed); B = clocks(t, dry, rng); c = list(CT.RATE)[ci]
    T = t.max() - t.min(); tau = (t - t.min()) / T; ks = ks_for(c, pmin, pmax)
    base = B[c] - B[c][0]; out = []
    for si, sc in enumerate(SC):
        for k in ks:
            p, amp = harm_p(y, w, base * sc, tau, k)
            out.append((si, ci, int(k), k * CT.RATE[c] * sc, p, amp))
    return exp, out, T

def decide_B(rows, T):
    """rows: (si, clock, k, freq c/d, p, amp). Masks: wrong-clock lines p < 1e-4 within 2/T; notch m/365.25, m = 1, 2."""
    rows = np.array([(r[0], r[2], r[3], r[4], r[5], r[1]) for r in rows], float)
    notch = lambda f: np.any([abs(f - m / 365.25) < 2 / T for m in (1, 2)])
    true = rows[rows[:, 0] == 0]; wrong = rows[rows[:, 0] > 0]
    lines = wrong[wrong[:, 3] < 1e-4]
    def masked(f, excl=None):
        L = lines if excl is None else lines[lines[:, 0] != excl]
        if len(L) == 0: return False, 1.0
        near = np.abs(L[:, 2] - f) < 2 / T
        return bool(near.any()), (L[near, 3].min() if near.any() else 1.0)
    counted = [r for r in true if not notch(r[2]) and not masked(r[2])[0]]
    nmask = sum(1 for r in true if masked(r[2])[0]); n = len(counted); thr = ALPHA / max(n, 1)
    # leave-one-out wrong clocks
    mins = []
    for si in range(1, len(SC)):
        Wr = wrong[wrong[:, 0] == si]; c_ = [r for r in Wr if not notch(r[2]) and not masked(r[2], si)[0]]
        mins.append(min([r[3] for r in c_], default=1.0))
    mins = np.array(mins); fire = int((mins < thr).sum())
    emp = thr if fire <= 1 else min(thr, np.sort(mins)[1] * 0.999)
    ps = np.array([r[3] for r in counted])
    masked_cands = [r for r in true if masked(r[2])[0] and r[3] < emp and r[3] <= 1e-3 * masked(r[2])[1]]
    return dict(n=n, thr=thr, emp=emp, fire=fire, mins=np.sort(mins)[:3], best=sorted(counted, key=lambda r: r[3])[:5],
                n01=float(np.mean(ps < 0.01)) if n else 0, n001=float(np.mean(ps < 1e-3)) if n else 0, nmask=nmask,
                passing=int((ps < emp).sum()), masked_cands=len(masked_cands))

def part_B(dry, inject):
    tag = "dry" if dry else "reg"
    if inject: return inject_B()
    log = open("runs/%s_B.txt" % tag, "w"); t0 = time.time()
    say(log, "D9 Part B %s  %s  six rotation clocks (true synodic + sidereal), 40 wrong clocks, decoys 5<=|j|<=60" % (tag, dt.datetime.now().strftime("%F %T")))
    exps = ("BX", "SK") if dry else ("BX",)                                   # Amendment 3: SK Part B not run
    for exp in exps:
        jobs = [(exp, dry, 20261018 if dry else 0, ci, None) for ci in range(len(CT.RATE))]
        with Pool(NPROC) as pool: res = pool.map(B_job, jobs)
        rows = [r for _, out, _ in res for r in out]; T = res[0][2]; names = list(CT.RATE)
        d = decide_B(rows, T)
        say(log, "%s: span %.0f d; counted tests %d (masked %d); Bonferroni %.3g; wrong clocks firing %d/40 (lowest %s) -> threshold %.3g" % (
            exp, T, d["n"], d["nmask"], d["thr"], d["fire"], " ".join("%.1e" % m for m in d["mins"]), d["emp"]))
        say(log, "   null check %.2f%% / %.3f%%; tests passing %d; masked candidates %d" % (100 * d["n01"], 100 * d["n001"], d["passing"], d["masked_cands"]))
        pall = np.array([r[4] for r in rows])
        say(log, "   POOLED (true + 40 wrong clocks; Amendments 3-4): %d tests, %.2f%% below 0.01, %.3f%% below 1e-3" % (len(pall), 100 * np.mean(pall < 0.01), 100 * np.mean(pall < 1e-3)))
        for r in d["best"]:
            say(log, "   best p %.2e  %s k=%d  f=%.5f c/d (period %.2f d)  amplitude %.4f" % (r[3], names[int(r[5])], int(r[1]), r[2], 1 / r[2], r[4]))
        if dry:
            gate = d["fire"] <= 1 and 0.5 <= 100 * d["n01"] <= 2.0
            say(log, "   DRY GATE %s: %s" % (exp, "PASSED" if gate else "FAILED"))
    say(log, "DONE %s Part B in %.0f s" % (tag, time.time() - t0))

def inject_B():
    log = open("runs/inj_B.txt", "w"); rng = np.random.default_rng(20261019)
    say(log, "D9 Part B injections: rate x (1 + eps s(t)), s = +-1 square wave on Carrington harmonic k, 5 random phases; "
             "recovered = p below the registered run's threshold and not masked (or 1e3 below its masking line)")
    thr = {}
    for ln in open("runs/reg_B.txt"):
        if " -> threshold " in ln: thr[ln.split(":")[0]] = float(ln.rsplit(" ", 1)[1])
    for exp, ks in (("BX", (4, 16)),):                                          # Amendment 3: SK Part B not run
        t = load()["bx_t"] if exp == "BX" else load()["sk_tm"]
        B = clocks(t, False, None); base = B["carr"] - B["carr"][0]
        for k in ks:
            for eps in EPS:
                rec = []
                for ph in rng.uniform(0, 1, 5):
                    s = np.where(np.sin(2 * np.pi * (k * base + ph)) >= 0, 1.0, -1.0)
                    tt, y, w, (pmin, pmax) = B_series(exp, 1 + eps * s)
                    Tspan = tt.max() - tt.min(); tau = (tt - tt.min()) / Tspan
                    p, _ = harm_p(y, w, base, tau, k)
                    # masking check: wrong Carrington clocks' harmonics within 2/T of the injected frequency
                    f = k * CT.RATE["carr"]; pm = 1.0
                    for sc in SC[1:]:
                        kk = int(round(f / (CT.RATE["carr"] * sc)))
                        if kk >= 1 and abs(kk * CT.RATE["carr"] * sc - f) < 2 / Tspan:
                            pm = min(pm, harm_p(y, w, base * sc, tau, kk)[0])
                    rec.append(p < thr[exp] and (pm >= 1e-4 or p <= 1e-3 * pm))
                say(log, "%s Carrington k=%d (%.2f d) eps %.0e: %d/5 recovered" % (exp, k, 27.2753 / k, eps, sum(rec)))
                if all(rec): break
    say(log, "DONE")


if __name__ == "__main__":
    a = sys.argv[1:]
    if not a: sys.exit(__doc__)
    if a[0] == "prep": prep()
    elif a[0] == "A": part_A("--dry" in a, "--inject" in a)
    elif a[0] == "B": part_B("--dry" in a, "--inject" in a)
    else: sys.exit(__doc__)
