#!/usr/bin/env python3
"""D19 scoring (code of D18, seeds 19): families P (T1a unison, T1b period comb, T1c frequency comb, T1l ordered sequence, T1f repeat,
T1j global comb, T1n guiding-radius tape) and T2 (stability); stratum C scores T1b/T1c against the residual shuffle.
Modes (each writes into <run_dir>):
  std   200 null realisations  -> per-group mean, sd and 2nd-largest null value of every statistic
  maxt  1000 null realisations -> family maxima (decision thresholds) and per-group largest null z
  dry   50 dry realisations (seeds 1..50) treated as data -> gates G1 and G2
  real  the catalogue itself. Refuses to run unless <run_dir>/SEALED_OK and <run_dir>/GATES_OK exist.
Usage: d19_run.py <mode> <prep_dir> <run_dir> <nproc> [count]
Null realisation r of phase p uses numpy default_rng([19, p, r]) (p: std 1, maxt 2, dry 3)."""
import os, sys, json, math, time
import numpy as np
import scipy.sparse as sp
from multiprocessing import Pool

MODE, PREP, RUN, NPROC = sys.argv[1], os.path.expanduser(sys.argv[2]), os.path.expanduser(sys.argv[3]), int(sys.argv[4])
COUNT = int(sys.argv[5]) if len(sys.argv) > 5 else None
PAR = json.load(open(os.path.join(PREP, "params.json")))
os.makedirs(RUN, exist_ok=True)
KS = (16, 32, 64)
Z = np.load(os.path.join(PREP, "prep.npz"))
P0_, U0_, E0_, SPK0_, V0_ = Z["P"].astype("f8"), Z["u"].astype("f8"), Z["eP"].astype("f8"), Z["spike"], Z["vstab"].astype("f8")
V0_ = np.where(np.isfinite(V0_), V0_, 0.5)
XYZ, RSTAR = Z["xyz"].astype("f8"), Z["r_star"].astype("f8")
IDX = Z["idx"]
NS = len(P0_); NG = IDX.shape[0]
N2O, N2LO, N2HI = Z["n2_order"], Z["n2_lo"].astype(np.int64), Z["n2_hi"].astype(np.int64)
N1P, N1I = Z["n1_indptr"], Z["n1_ind"]
N1S = np.diff(N1P)
SPB, SPE = Z["spike_bins"], Z["spike_edges"]
BPRP = Z["bprp"]
STRAT = {k: Z["strat%d" % k] for k in KS}
OA = {k: Z["oa%d" % k] for k in KS}; OB = {k: Z["ob%d" % k] for k in KS}
OKA = {k: Z["oka%d" % k] for k in KS}; OKB = {k: Z["okb%d" % k] for k in KS}
NONOV = {k: Z["nonov%d" % k] for k in KS}
W_UNI = PAR["unison_w"]
POOL_MIN = PAR["pool_min"]
PMIN, PMAX = PAR["p_min"], PAR["p_max"]
# base grids: period comb P0 from p0_min to 15 d; frequency comb expressed as the period Q = 1/f0 from 3 to 135 d
GB = np.exp(np.arange(math.log(PAR["p0_min"]), math.log(PMAX / 3.0) + 1e-9, PAR["comb_step"]))
GQ = np.exp(np.arange(math.log(3.0 * PMIN), math.log(3.0 * PMAX) + 1e-9, PAR["comb_step"]))
GBJ = np.exp(np.arange(math.log(PAR["p0_min"]), math.log(PMAX / 3.0) + 1e-9, PAR["comb_step"] / 2))
GQJ = np.exp(np.arange(math.log(3.0 * PMIN), math.log(3.0 * PMAX) + 1e-9, PAR["comb_step"] / 2))


def in_spike(p):
    j = np.clip((np.log10(np.maximum(p, 1e-9)) / 0.005).astype(np.int64), 0, len(SPB) - 1)
    return SPB[j] & (p >= 1.0)


BOK_B, BOK_Q = ~in_spike(GB), ~in_spike(GQ)
BOKJ_B, BOKJ_Q = ~in_spike(GBJ), ~in_spike(GQJ)
NBIN_B, NBIN_Q = (len(GB) + 1) // 2, (len(GQ) + 1) // 2
STATS = ("a", "b", "c", "la", "lb", "t2")
ROWS = {}; AMAT = {}
for k in KS:
    for s in (1, 2, 3):
        rows = np.where(STRAT[k] == s)[0]
        ROWS[(k, s)] = rows
        if len(rows):
            mem = IDX[rows, :k]
            AMAT[(k, s)] = sp.csr_matrix((np.ones(mem.size, np.float32), mem.ravel(), np.arange(0, mem.size + 1, k)),
                                          shape=(len(rows), NS))
# guiding-radius tape: usable stars, cells for the permutation, detrended residual
RGOK = Z["rg_ok"]
TN = {}
if RGOK.sum() >= 2000:
    rg = Z["Rg"][RGOK]; un = U0_[RGOK]
    o = np.argsort(rg); rgs, us = rg[o], un[o]
    half = PAR["rg_detrend"] / 2.0
    lo = np.searchsorted(rgs, rgs - half); hi = np.searchsorted(rgs, rgs + half)
    step = max(1, len(rgs) // 4000)
    knots = np.arange(0, len(rgs), step)
    medk = np.array([np.median(us[lo[i]:hi[i]]) for i in knots])
    trend = np.interp(rgs, rgs[knots], medk)
    res = np.empty(len(rg)); res[o] = us - trend
    def terc(x):
        q = np.nanpercentile(x, [100 / 3.0, 200 / 3.0]); return np.digitize(x, q)
    cellid = (np.floor(rg / PAR["rg_detrend"]).astype(np.int64) * 1000 + terc(np.abs(Z["vz"][RGOK])) * 100 + terc(Z["epi"][RGOK]) * 10
              + Z["band"][RGOK])
    TN = {"rg": rg, "res": res, "cell": cellid, "osort": np.argsort(cellid, kind="stable"),
          "om": 2 * np.pi / np.exp(np.linspace(math.log(PAR["rg_ls_min"]), math.log(PAR["rg_ls_max"]), 200))}
CAT_NAMES = ["jP", "jF"] + (["nF%d" % w for w in PAR["rg_slabs"]] + ["nLS"] if TN else [])


# ------------------------------------------------------------------ statistics
def unison(U, w):
    """largest number of values of each row of the sorted array U inside one window of width w"""
    n, k = U.shape
    lo = np.ones(n, np.int64); hi = np.full(n, k, np.int64)
    ar = np.arange(k)[None, :]
    while (lo < hi).any():
        mid = (lo + hi + 1) // 2
        j = np.minimum(ar + mid[:, None] - 1, k - 1)
        span = np.take_along_axis(U, j, axis=1) - U
        span[(ar + mid[:, None] - 1) > (k - 1)] = np.inf
        ok = (span <= w).any(axis=1)
        lo = np.where(ok, mid, lo); hi = np.where(ok, hi, mid - 1)
    # ties broken by tightness: m + (1 - span of the tightest m-member window / w); m = 1 scores 1.0
    j = np.minimum(ar + lo[:, None] - 1, k - 1)
    span = np.take_along_axis(U, j, axis=1) - U
    span[(ar + lo[:, None] - 1) > (k - 1)] = np.inf
    frac = np.where(lo > 1, 1.0 - span.min(axis=1) / w, 0.0)
    return (lo + np.clip(frac, 0.0, 0.999)).astype(np.float32)


def seq_resid(lp, col, k):
    """running median (7 members adjacent in colour) of log P against colour inside each group; returns sequence
    and residual in colour order, and the order"""
    oc = np.argsort(col, axis=1, kind="stable")
    lps = np.take_along_axis(lp, oc, axis=1)
    padl = np.pad(lps, ((0, 0), (3, 3)), mode="edge")
    seq_s = np.median(np.stack([padl[:, i:i + k] for i in range(7)], axis=2), axis=2)
    return seq_s, lps - seq_s, oc


def comb_tables(P, eP, spike, grid, freq, bok):
    """cos table (stars x bases) already multiplied by the inclusion mask, and the mask itself (float32)"""
    C = np.empty((len(P), len(grid)), np.float32); W = np.empty((len(P), len(grid)), np.float32)
    for a in range(0, len(P), 50000):
        b = min(len(P), a + 50000)
        p = P[a:b, None]; e = (eP[a:b] * P[a:b])[:, None]
        if not freq:
            ph = p / grid[None, :]; inc = e < grid[None, :] / 5.0
        else:
            ph = grid[None, :] / p; inc = (eP[a:b, None] * grid[None, :] / p) < 0.2
        inc = inc & (~spike[a:b, None]) & bok[None, :]
        W[a:b] = inc
        C[a:b] = np.cos(2 * np.pi * ph) * inc
    return C, W


def comb_groups(A, C, W, medP, grid, freq):
    n = A.shape[0]
    stat = np.full(n, np.nan, np.float32); arg = np.full(n, -1, np.int32)
    for a in range(0, n, 20000):
        b = min(n, a + 20000)
        S = A[a:b] @ C; nb = A[a:b] @ W
        lim = (grid[None, :] <= medP[a:b, None] / 3.0) if not freq else (grid[None, :] >= 3.0 * medP[a:b, None])
        valid = (nb >= 8) & lim
        q = np.where(valid, S * np.sqrt(2.0 / np.maximum(nb, 1)), -np.inf)
        j = q.argmax(axis=1); m = q[np.arange(b - a), j]
        ok = np.isfinite(m)
        stat[a:b] = np.where(ok, m, np.nan); arg[a:b] = np.where(ok, j, -1)
    return stat, arg


def comb_direct(Pm, ePm, spkm, grid, freq, bok):
    """comb for explicit member matrices (stratum C); Pm (n, k)"""
    n = Pm.shape[0]
    stat = np.full(n, np.nan, np.float32); arg = np.full(n, -1, np.int32)
    medP = np.median(Pm, axis=1)
    for a in range(0, n, 2000):
        b = min(n, a + 2000)
        p = Pm[a:b, :, None]
        if not freq:
            ph = p / grid[None, None, :]; inc = (ePm[a:b, :, None] * p) < grid[None, None, :] / 5.0
            lim = grid[None, :] <= medP[a:b, None] / 3.0
        else:
            ph = grid[None, None, :] / p; inc = (ePm[a:b, :, None] * grid[None, None, :] / p) < 0.2
            lim = grid[None, :] >= 3.0 * medP[a:b, None]
        inc = inc & (~spkm[a:b, :, None]) & bok[None, None, :]
        S = (np.cos(2 * np.pi * ph) * inc).sum(axis=1); nb = inc.sum(axis=1)
        valid = (nb >= 8) & lim
        q = np.where(valid, S * np.sqrt(2.0 / np.maximum(nb, 1)), -np.inf)
        j = q.argmax(axis=1); m = q[np.arange(b - a), j]
        ok = np.isfinite(m)
        stat[a:b] = np.where(ok, m, np.nan); arg[a:b] = np.where(ok, j, -1)
    return stat, arg


def serial(u, O):
    """largest |z| of the serial correlation at lags 1-3 of u read in the order O (rows; -1 = padding)"""
    pad = O < 0
    x = u[np.where(pad, 0, O)]
    x[pad] = np.nan
    nv = (~pad).sum(axis=1)
    x = x - np.nanmean(x, axis=1, keepdims=True)
    x[pad] = 0.0
    den = (x * x).sum(axis=1)
    best = np.zeros(len(O)); r1 = None
    for L in (1, 2, 3):
        r = (x[:, :-L] * x[:, L:]).sum(axis=1) / np.where(den > 0, den, np.nan)
        if L == 1:
            r1 = r
        best = np.fmax(best, np.abs(r) * np.sqrt(nv))
    return best.astype(np.float32), r1.astype(np.float32)


def global_comb(P, eP, spike):
    out = []
    m = ~spike
    P, eP = P[m], eP[m]
    med = np.median(P)
    for grid, freq, bok in ((GBJ, False, BOKJ_B), (GQJ, True, BOKJ_Q)):
        best = -np.inf
        for a in range(0, len(grid), 40):
            g = grid[a:a + 40]; okb = bok[a:a + 40]
            if not freq:
                ph = P[:, None] / g[None, :]; inc = (eP * P)[:, None] < g[None, :] / 5.0; lim = g <= med / 3.0
            else:
                ph = g[None, :] / P[:, None]; inc = (eP[:, None] * g[None, :] / P[:, None]) < 0.2; lim = g >= 3.0 * med
            S = (np.cos(2 * np.pi * ph) * inc).sum(axis=0); nb = inc.sum(axis=0)
            q = np.where(lim & okb & (nb >= 100), S * np.sqrt(2.0 / np.maximum(nb, 1)), -np.inf)
            best = max(best, float(q.max()))
        out.append(best)
    return out


def tape(res):
    rg = TN["rg"]; out = []
    for w in PAR["rg_slabs"]:
        sl = np.floor(rg / w).astype(np.int64); sl -= sl.min()
        cnt = np.bincount(sl); sm = np.bincount(sl, res)
        keep = cnt >= 5
        mean_s = sm[keep] / cnt[keep]
        inb = keep[sl]
        tot = res[inb].mean()
        ssb = (cnt[keep] * (mean_s - tot) ** 2).sum() / max(keep.sum() - 1, 1)
        mfull = np.zeros(len(cnt)); mfull[keep] = mean_s
        ssw = ((res[inb] - mfull[sl[inb]]) ** 2).sum() / max(inb.sum() - keep.sum(), 1)
        out.append(float(ssb / ssw))
    x = res - res.mean()
    best = 0.0
    for a in range(0, len(TN["om"]), 25):
        ph = rg[:, None] * TN["om"][None, a:a + 25]
        pw = ((x[:, None] * np.cos(ph)).sum(axis=0) ** 2 + (x[:, None] * np.sin(ph)).sum(axis=0) ** 2) / (x * x).sum()
        best = max(best, float(pw.max()))
    out.append(best)
    return out


# ------------------------------------------------------------------ null draws
def draw_n2(rng):
    don = np.arange(NS)
    size = N2HI - N2LO
    todo = np.where(size - 1 >= POOL_MIN)[0]
    for _ in range(8):
        if not len(todo):
            break
        cand = N2O[N2LO[todo] + np.floor(rng.random(len(todo)) * size[todo]).astype(np.int64)]
        d = np.sqrt(((XYZ[cand] - XYZ[todo]) ** 2).sum(axis=1))
        good = (cand != todo) & (d > 3.0 * RSTAR[todo])
        don[todo[good]] = cand[good]
        todo = todo[~good]
    return don, len(todo)


def draw_n1(rng):
    don = np.arange(NS)
    ok = np.where(N1S >= POOL_MIN)[0]
    don[ok] = N1I[N1P[ok] + np.floor(rng.random(len(ok)) * N1S[ok]).astype(np.int64)]
    return don


def score(values_by_stratum, rngC=None, realC=False):
    """values_by_stratum: {1: (P, u, eP, spike, v), 2: (...)}; returns per-group statistic arrays and T1f histograms"""
    R = {(s, k): np.full(NG, np.nan, np.float32) for s in STATS for k in KS}
    F = {}
    for st in (1, 2):
        if st not in values_by_stratum:
            continue
        P, u, eP, spike, v = values_by_stratum[st]
        if not any(len(ROWS[(k, st)]) for k in KS):
            continue
        tabs = {}
        for name, grid, freq, bok in (("b", GB, False, BOK_B), ("c", GQ, True, BOK_Q)):
            C, W = comb_tables(P, eP, spike, grid, freq, bok)
            for k in KS:
                rows = ROWS[(k, st)]
                if not len(rows):
                    continue
                medP = np.median(P[IDX[rows, :k]], axis=1)
                stat, arg = comb_groups(AMAT[(k, st)], C, W, medP, grid, freq)
                R[(name, k)][rows] = stat
                no = NONOV[k][rows] & (arg >= 0)
                F[(name, k, st)] = np.bincount(arg[no] // 2, minlength=NBIN_B if name == "b" else NBIN_Q).astype(np.float32)
            del C, W
        for k in KS:
            rows = ROWS[(k, st)]
            if not len(rows):
                continue
            mem = IDX[rows, :k]
            R[("a", k)][rows] = unison(np.sort(u[mem], axis=1), W_UNI)
            za, _ = serial(u, OA[k][rows]); za[~OKA[k][rows]] = np.nan
            zb, _ = serial(u, OB[k][rows]); zb[~OKB[k][rows]] = np.nan
            R[("la", k)][rows] = za; R[("lb", k)][rows] = zb
            R[("t2", k)][rows] = -(v[mem] - 0.5).sum(axis=1) * math.sqrt(12.0 / k)
    # stratum C: combs only, on raw periods; null = residual shuffle about the group's own period-colour sequence
    for k in KS:
        rows = ROWS[(k, 3)]
        if not len(rows):
            continue
        mem = IDX[rows, :k]
        Pm = P0_[mem]; em = E0_[mem]; sm = SPK0_[mem]
        seq_s, res_s, oc = seq_resid(np.log10(Pm), BPRP[mem], k)
        if not realC:
            pick = rngC.integers(0, k, size=res_s.shape)
            new_s = seq_s + np.take_along_axis(res_s, pick, axis=1)
            newlp = np.empty_like(seq_s); np.put_along_axis(newlp, oc, new_s, axis=1)
            Pm = np.clip(10 ** newlp, 0.2, 200.0); sm = in_spike(Pm)
            # positive control G4 reference: ordinary unison of these groups under the N2 relabelling
            if 2 in values_by_stratum:
                R[("a", k)][rows] = unison(np.sort(values_by_stratum[2][1][mem], axis=1), W_UNI)
        else:
            # positive control G4: unison of the residuals to the group's own period-colour sequence
            R[("a", k)][rows] = unison(np.sort(res_s, axis=1), W_UNI)
        for name, grid, freq, bok in (("b", GB, False, BOK_B), ("c", GQ, True, BOK_Q)):
            stat, arg = comb_direct(Pm, em, sm, grid, freq, bok)
            R[(name, k)][rows] = stat
    return R, F


def realisation(args):
    phase, r = args
    rng = np.random.default_rng([19, phase, r])
    vals = {}
    d1 = draw_n1(rng)
    vals[1] = (P0_[d1], U0_[d1], E0_[d1], SPK0_[d1], V0_[d1])
    d2, left = draw_n2(rng)
    vals[2] = (P0_[d2], U0_[d2], E0_[d2], SPK0_[d2], V0_[d2])
    R, F = score(vals, rngC=rng)
    # catalogue-wide: global comb on smoothed periods; guiding-radius tape on permuted residuals
    # smoothed periods: each non-spike star's period times a log-normal factor, redrawn until it lands inside the
    # period range and outside the spike windows (so that the edges and holes of the real distribution are kept)
    m0 = ~SPK0_
    base = P0_[m0]; Pj = base.copy(); todo = np.arange(len(base))
    for _ in range(40):
        cand = base[todo] * np.exp(PAR["global_smooth"] * rng.standard_normal(len(todo)))
        good = (cand >= PMIN) & (cand <= PMAX) & ~in_spike(cand)
        Pj[todo[good]] = cand[good]; todo = todo[~good]
        if not len(todo):
            break
    cat = global_comb(Pj, E0_[m0], np.zeros(len(Pj), bool))
    if TN:
        perm = np.lexsort((rng.random(len(TN["cell"])), TN["cell"]))
        res = np.empty(len(perm)); res[TN["osort"]] = TN["res"][perm]
        cat += tape(res)
    return r, R, F, np.array(cat), left


def real_scores():
    vals = {1: (P0_, U0_, E0_, SPK0_, V0_), 2: (P0_, U0_, E0_, SPK0_, V0_)}
    R, F = score(vals, realC=True)
    cat = global_comb(P0_, E0_, SPK0_)
    if TN:
        cat += tape(TN["res"])
    return R, F, np.array(cat)


def keyname(s, k):
    return "%s%d" % (s, k)


def zscore(R, F, cat, S):
    """standardise against the std phase; returns z arrays per (stat, k), T1f numbers, catalogue-wide z"""
    Zs = {}
    for s in STATS:
        for k in KS:
            mu, sd, nn = S["mu_" + keyname(s, k)], S["sd_" + keyname(s, k)], S["n_" + keyname(s, k)]
            z = (R[(s, k)] - mu) / sd
            z[~((sd > 0) & (nn >= 100))] = np.nan
            Zs[(s, k)] = z
    Zf = {}
    for key, h in F.items():
        name = "f_%s%d_%d" % key
        mu, sd = S["mu_" + name], S["sd_" + name]
        # scatter floored at the Poisson value so that an almost-always-empty bin cannot give a huge score
        sdf = np.maximum(sd, np.sqrt(np.maximum(mu, 1.0)))
        Zf[key] = float(np.max((h - mu) / sdf))
    zc = (cat - S["mu_cat"]) / S["sd_cat"]
    return Zs, Zf, zc


def family_max(Zs, Zf, zc):
    """maxima per stratum and family: P (a, b, c, la, lb + T1f + catalogue-wide), T2, and stratum C (b, c)"""
    out = {}
    per = {}
    for st in (1, 2):
        best = -np.inf
        for s in ("a", "b", "c", "la", "lb"):
            for k in KS:
                rows = ROWS[(k, st)]
                m = np.nanmax(Zs[(s, k)][rows]) if len(rows) and np.isfinite(Zs[(s, k)][rows]).any() else -np.inf
                per["%d_%s%d" % (st, s, k)] = float(m); best = max(best, m)
        for key, v in Zf.items():
            if key[2] == st and np.isfinite(v):
                per["%d_f%s%d" % (st, key[0], key[1])] = float(v); best = max(best, v)
        for nm, v in zip(CAT_NAMES, zc):
            per["%d_%s" % (st, nm)] = float(v); best = max(best, float(v))
        out["P%d" % st] = float(best)
        t2 = -np.inf
        for k in KS:
            rows = ROWS[(k, st)]
            m = np.nanmax(Zs[("t2", k)][rows]) if len(rows) and np.isfinite(Zs[("t2", k)][rows]).any() else -np.inf
            per["%d_t2%d" % (st, k)] = float(m); t2 = max(t2, m)
        out["T2%d" % st] = float(t2)
    best = -np.inf
    for s in ("b", "c"):
        for k in KS:
            rows = ROWS[(k, 3)]
            m = np.nanmax(Zs[(s, k)][rows]) if len(rows) and np.isfinite(Zs[(s, k)][rows]).any() else -np.inf
            per["3_%s%d" % (s, k)] = float(m); best = max(best, m)
    out["C"] = float(best)
    return out, per


def main():
    t0 = time.time()
    if MODE == "std":
        n = COUNT or 200
        acc = {}
        cats = np.zeros((n, len(CAT_NAMES))); fs = {}
        with Pool(NPROC) as pool:
            for i, (r, R, F, cat, left) in enumerate(pool.imap_unordered(realisation, [(1, r) for r in range(n)])):
                for key, x in R.items():
                    a = acc.setdefault(key, {"s": np.zeros(NG), "ss": np.zeros(NG), "n": np.zeros(NG, np.int32),
                                             "t1": np.full(NG, -np.inf, np.float32), "t2": np.full(NG, -np.inf, np.float32)})
                    ok = np.isfinite(x)
                    xx = np.where(ok, x, 0.0).astype(np.float64)
                    a["s"] += xx; a["ss"] += xx * xx; a["n"] += ok
                    xm = np.where(ok, x, -np.inf)
                    newt1 = np.maximum(a["t1"], xm)
                    a["t2"] = np.maximum(a["t2"], np.minimum(a["t1"], xm)); a["t1"] = newt1
                for key, h in F.items():
                    fs.setdefault(key, []).append(h)
                cats[r] = cat
                if i % 10 == 0:
                    print("std", i + 1, "of", n, "%.0f s" % (time.time() - t0), "undrawn", left, flush=True)
        S = {}
        for (s, k), a in acc.items():
            nn = np.maximum(a["n"], 1)
            mu = a["s"] / nn; var = np.maximum(a["ss"] / nn - mu * mu, 0) * nn / np.maximum(nn - 1, 1)
            S["mu_" + keyname(s, k)] = mu.astype(np.float32); S["sd_" + keyname(s, k)] = np.sqrt(var).astype(np.float32)
            S["n_" + keyname(s, k)] = a["n"]; S["q99_" + keyname(s, k)] = a["t2"]
        for key, hs in fs.items():
            hs = np.array(hs); name = "f_%s%d_%d" % key
            S["mu_" + name] = hs.mean(axis=0); S["sd_" + name] = hs.std(axis=0, ddof=1)
        S["mu_cat"] = cats.mean(axis=0); S["sd_cat"] = cats.std(axis=0, ddof=1); S["cats"] = cats
        np.savez(os.path.join(RUN, "std.npz"), **S)
        print("STD DONE", n, "%.0f s" % (time.time() - t0), flush=True)
        return
    S = dict(np.load(os.path.join(RUN, "std.npz")))
    if MODE in ("maxt", "dry"):
        phase = 2 if MODE == "maxt" else 3
        n = COUNT or (1000 if MODE == "maxt" else 50)
        seeds = list(range(n)) if MODE == "maxt" else list(range(1, n + 1))
        fam = []; pers = []; gmax = {}
        g1 = None
        with Pool(NPROC) as pool:
            for i, (r, R, F, cat, left) in enumerate(pool.imap_unordered(realisation, [(phase, r) for r in seeds])):
                Zs, Zf, zc = zscore(R, F, cat, S)
                o, per = family_max(Zs, Zf, zc)
                o["r"] = r; fam.append(o); per["r"] = r; pers.append(per)
                if MODE == "maxt":
                    for key, z in Zs.items():
                        g = gmax.setdefault(key, np.full(NG, -np.inf, np.float32))
                        np.fmax(g, z, out=g)
                elif r == 1:
                    g1 = {}
                    for (s, k), x in R.items():
                        for st in (1, 2, 3):
                            rows = ROWS[(k, st)]
                            if not len(rows):
                                continue
                            ok = np.isfinite(x[rows]) & np.isfinite(S["q99_" + keyname(s, k)][rows])
                            if ok.sum() >= 200:
                                g1["%d_%s%d" % (st, s, k)] = [int(ok.sum()), float(np.mean(x[rows][ok] > S["q99_" + keyname(s, k)][rows][ok]))]
                if i % 10 == 0:
                    print(MODE, i + 1, "of", n, "%.0f s" % (time.time() - t0), flush=True)
        fam.sort(key=lambda d: d["r"]); pers.sort(key=lambda d: d["r"])
        if MODE == "maxt":
            np.savez(os.path.join(RUN, "maxt_groupmax.npz"), **{keyname(s, k): v for (s, k), v in gmax.items()})
            thr = {f: float(np.sort([d[f] for d in fam])[-10]) if len(fam) >= 1000 else None for f in ("P1", "P2", "T21", "T22", "C")}
            json.dump({"families": fam, "per_stat": pers, "threshold": thr, "n": len(fam)}, open(os.path.join(RUN, "maxt.json"), "w"))
            print("MAXT DONE thresholds", thr, "%.0f s" % (time.time() - t0), flush=True)
        else:
            json.dump({"families": fam, "per_stat": pers, "g1": g1}, open(os.path.join(RUN, "dry.json"), "w"))
            print("DRY DONE %.0f s" % (time.time() - t0), flush=True)
        return
    if MODE in ("real", "fakereal"):
        if MODE == "fakereal":
            # test of the reporting chain only: null realisation 999 of the dry phase stands in for the catalogue
            _, R, F, cat, _ = realisation((3, 999))
        else:
            if not (os.path.exists(os.path.join(RUN, "SEALED_OK")) and os.path.exists(os.path.join(RUN, "GATES_OK"))):
                sys.exit("REFUSED: the registration is not sealed or the gates have not passed")
            R, F, cat = real_scores()
        Zs, Zf, zc = zscore(R, F, cat, S)
        o, per = family_max(Zs, Zf, zc)
        np.savez(os.path.join(RUN, "real.npz"), cat=cat, zc=zc, **{"z_" + keyname(s, k): v for (s, k), v in Zs.items()},
                 **{"x_" + keyname(s, k): v for (s, k), v in R.items()}, **{"f_%s%d_%d" % key: v for key, v in F.items()})
        json.dump({"families": o, "per_stat": per, "t1f": {"%s%d_%d" % k: v for k, v in Zf.items()},
                   "cat_names": CAT_NAMES, "cat": cat.tolist(), "zc": zc.tolist()}, open(os.path.join(RUN, "real.json"), "w"))
        print("REAL DONE %.0f s" % (time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
