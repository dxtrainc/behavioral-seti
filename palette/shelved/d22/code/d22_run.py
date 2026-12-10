#!/usr/bin/env python3
"""D22 scoring. Per transit y = x - c (d22_lib, d22_cm; c = common mode, or 0 if params "cm" is null). Time bins of width W
on two grids offset by W/2; s(i, b) = mean y of star i in bin b. For a group and a grid:
   S = sum over bins of [ (sum over members of s)^2 - sum over members of s^2 ] / 2  /  sqrt(number of member pairs sharing a bin)
and the statistic is the mean of S over the two grids. S > 0: members measured in the same bin deviate in the same sense.
Keys: k<16|32|64>_w<0.1|0.5>, stratum N1 groups of D20 pass K.
Null: every member is replaced by a control star drawn from its D20 local-sky pool (N1), carrying its own transits. A star
redraws (up to 8 times) until its donor is a scored star; a star with no pool (fewer than 20 controls) or no scored donor is left out of the group, in the null and in the data;
a control star drawn twice into one group counts once.
Modes: std (200, phase 1) -> per-group mean, sd; maxt (1000, phase 2) -> maxima; dry (50, phase 3, seeds 1..50); fakereal; real.
Usage: d22_run.py <mode> <run_dir> <nproc> [count]     run_dir holds params.json {"cm": [R, tau] or null, "nref": n, "cm_file": name}
Null realisation r of phase p uses numpy default_rng([22, p, r])."""
import os, sys, json, time
import numpy as np
import scipy.sparse as sp
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import d22_lib as B
MODE, RUN = sys.argv[1], os.path.expanduser(sys.argv[2]); NPROC = int(sys.argv[3]) if len(sys.argv) > 3 else 1; COUNT = int(sys.argv[4]) if len(sys.argv) > 4 else None
PAR = json.load(open(os.path.join(RUN, "params.json")))
KS = (16, 32, 64); WS = (0.1, 0.5); KEYS = ["k%d_w%g" % (k, W) for k in KS for W in WS]; MIN_PAIRS = 20; POOL_MIN = 20
Z = B.geom(); E = B.epochs(); T, STAR, PTR = E["t"], E["star"], E["ptr"]; NS = len(PTR) - 1; IDX = Z["idx"]; NG = IDX.shape[0]
if PAR.get("cm"):
    _C = np.load(os.path.join(B.DIR, PAR.get("cm_file", "cm_K.npz"))); _ci = [tuple(c) for c in _C["combos"]].index(tuple(PAR["cm"]))
    CMED = _C["med"][_ci].astype("f8"); CMED[_C["cnt"][_ci] < PAR["nref"]] = np.nan; del _C
else:
    CMED = np.zeros(len(T))
Y = E["x"] - CMED
SCORED = np.array([np.isfinite(Y[PTR[i]:PTR[i + 1]]).sum() >= B.MIN_TR for i in range(NS)])
Y[~SCORED[STAR]] = np.nan
T0 = np.floor(T.min()); SPAN = T.max() - T0
N1P, N1I = Z["n1_indptr"], Z["n1_ind"]; N1S = np.diff(N1P)
ROWS = {k: np.where(Z["strat%d" % k] == 1)[0] for k in KS}


def bins(t, W, g):
    return np.floor((t - T0) / W + 0.5 * g).astype(np.int64)


def build(W, g):
    nb = int(SPAN / W) + 3; v = np.isfinite(Y); key = STAR[v].astype(np.int64) * nb + bins(T[v], W, g)
    u, inv, n = np.unique(key, return_inverse=True, return_counts=True); mean = np.bincount(inv, Y[v]) / n
    M = sp.csr_matrix((mean, (u // nb, u % nb)), shape=(NS + 1, nb)); I = sp.csr_matrix((np.ones(len(u)), (u // nb, u % nb)), shape=(NS + 1, nb))
    return M, I, np.asarray(M.multiply(M).sum(axis=1)).ravel()


MAT = {(W, g): build(W, g) for W in WS for g in (0, 1)}


def rowsumsq(A):
    return np.asarray(A.multiply(A).sum(axis=1)).ravel()


def stat_members(mem):
    """mem: (groups, k) star indices, NS = left out -> {W: S per group}"""
    ng, k = mem.shape; Gm = sp.csr_matrix((np.ones(mem.size), mem.ravel(), np.arange(0, mem.size + 1, k)), shape=(ng, NS + 1))
    Gm.sum_duplicates(); Gm.data[:] = 1.0; out = {}
    for W in WS:
        acc = np.zeros(ng)
        for g in (0, 1):
            M, I, rsq = MAT[(W, g)]; raw = (rowsumsq(Gm @ M) - Gm @ rsq) / 2.0; N = Gm @ I
            pairs = (rowsumsq(N) - np.asarray(N.sum(axis=1)).ravel()) / 2.0
            acc += np.where(pairs >= MIN_PAIRS, raw / np.sqrt(np.maximum(pairs, 1.0)), np.nan)
        out[W] = acc / 2.0
    return out


def stat_series(series):
    """series: list of (t, y) per member (direct computation, for injected groups) -> {W: S}"""
    out = {}
    for W in WS:
        acc = 0.0
        for g in (0, 1):
            bb, ss = [], []
            for t, y in series:
                v = np.isfinite(y)
                if v.sum():
                    u, inv, n = np.unique(bins(t[v], W, g), return_inverse=True, return_counts=True); bb.append(u); ss.append(np.bincount(inv, y[v]) / n)
            bb, ss = np.concatenate(bb), np.concatenate(ss); u, inv, n = np.unique(bb, return_inverse=True, return_counts=True)
            A = np.bincount(inv, ss); Bq = np.bincount(inv, ss * ss); pairs = (n * (n - 1) / 2).sum()
            acc += ((A * A - Bq).sum() / 2.0) / np.sqrt(pairs) if pairs >= MIN_PAIRS else np.nan
        out[W] = acc / 2.0
    return out


def draw(rng):
    """donor of every star (NS = none)"""
    don = np.full(NS, NS, np.int64); todo = np.where(N1S >= POOL_MIN)[0]
    for _ in range(8):
        if not len(todo):
            break
        cand = N1I[N1P[todo] + np.floor(rng.random(len(todo)) * N1S[todo]).astype(np.int64)]
        good = SCORED[cand]; don[todo[good]] = cand[good]; todo = todo[~good]
    return don


def score(src):
    """src: star -> star map (NS = left out); returns {key: S over ROWS[k]}"""
    R = {}
    for k in KS:
        s = stat_members(src[IDX[ROWS[k], :k]])
        for W in WS:
            R["k%d_w%g" % (k, W)] = s[W]
    return R


IDENT = np.where(SCORED & (N1S >= POOL_MIN), np.arange(NS), NS)     # the data: members without a pool are left out, as in the null


def realisation(a):
    phase, r = a
    return r, {key: v.astype(np.float32) for key, v in score(draw(np.random.default_rng([22, phase, r]))).items()}


def zscore(R, S):
    out = {}
    for key in KEYS:
        z = (R[key] - S["mu_" + key]) / S["sd_" + key]; z[~(S["sd_" + key] > 0)] = np.nan; out[key] = z
    return out


def main():
    t0 = time.time()
    if MODE == "std":
        n = COUNT or 200; X = {key: np.empty((n, len(ROWS[int(key[1:3])])), np.float32) for key in KEYS}
        with Pool(NPROC) as p:
            for i, (r, R) in enumerate(p.imap_unordered(realisation, [(1, r) for r in range(n)])):
                for key in KEYS:
                    X[key][r] = R[key]
                if i % 50 == 0:
                    print("std", i + 1, "of", n, "%.0f s" % (time.time() - t0), flush=True)
        S = {}
        for key in KEYS:
            fin = np.isfinite(X[key]).mean(axis=0) >= 0.9
            S["mu_" + key] = np.where(fin, np.nanmean(X[key].astype("f8"), axis=0), np.nan); S["sd_" + key] = np.where(fin, np.nanstd(X[key].astype("f8"), axis=0, ddof=1), np.nan)
            S["q2_" + key] = np.sort(np.where(np.isfinite(X[key]), X[key], -np.inf), axis=0)[-2]
            print("   %s: groups %d | scored %d | null mean of S: median %.3f | null sd: median %.3f" % (key, len(fin), int(fin.sum()), np.nanmedian(S["mu_" + key]), np.nanmedian(S["sd_" + key])), flush=True)
        np.savez(os.path.join(RUN, "std.npz"), **S); print("STD DONE", n, "%.0f s" % (time.time() - t0), flush=True); return
    S = dict(np.load(os.path.join(RUN, "std.npz")))
    if MODE in ("maxt", "dry"):
        phase = 2 if MODE == "maxt" else 3; n = COUNT or (1000 if MODE == "maxt" else 50); seeds = list(range(n)) if MODE == "maxt" else list(range(1, n + 1)); pers = {}
        with Pool(NPROC) as p:
            for i, (r, R) in enumerate(p.imap_unordered(realisation, [(phase, r) for r in seeds])):
                Zs = zscore(R, S); per = {key: float(np.nanmax(Zs[key])) for key in KEYS}; per.update({"neg_" + key: float(np.nanmax(-Zs[key])) for key in KEYS}); per["r"] = r
                per.update({"bg_" + key: float(np.nanmean(R[key][np.isfinite(Zs[key])] > S["q2_" + key][np.isfinite(Zs[key])])) for key in KEYS}); pers[r] = per
                if i % 100 == 0:
                    print(MODE, i + 1, "of", n, "%.0f s" % (time.time() - t0), flush=True)
        json.dump({"per_stat": [pers[r] for r in seeds], "n": n}, open(os.path.join(RUN, MODE + ".json"), "w")); print(MODE.upper(), "DONE %.0f s" % (time.time() - t0), flush=True); return
    if MODE in ("real", "fakereal"):
        if MODE == "fakereal":
            src = draw(np.random.default_rng([22, 3, 999]))     # test of the reporting chain only: a null realisation stands in for the data
        else:
            if not (os.path.exists(os.path.join(RUN, "SEALED_OK")) and os.path.exists(os.path.join(RUN, "GATES_OK"))):
                sys.exit("REFUSED: the registration is not sealed or the gates have not passed")
            src = IDENT
        R = score(src); Zs = zscore(R, S)
        np.savez(os.path.join(RUN, "real.npz"), **{"z_" + key: Zs[key] for key in KEYS}, **{"s_" + key: R[key] for key in KEYS})
        json.dump({"per_stat": {key: float(np.nanmax(Zs[key])) for key in KEYS}, "fake": MODE == "fakereal"}, open(os.path.join(RUN, "real.json"), "w")); print("REAL DONE %.0f s" % (time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
