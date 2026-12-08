#!/usr/bin/env python3
"""D20 scoring. One statistic per group: G = - sum(w q) / sqrt(sum(w^2)) over its k members (w, q from d20_prep.py; a star
without a scored value has w = 0). G > 0: the members' colour response is weaker than their cells' (towards grey).
Keys: <stratum>_g<k> (grey side) and <stratum>_h<k> (z of -G: stronger colour response; leads only).
Null: every star's q is replaced by the q of a control star drawn from its D18 pool (stratum 1: local-sky pool N1,
strata 2 and 3: scan-matched pool N2), weights stay with the star. Draw rules are those of d18_run.py (draw_n1, draw_n2)
with one addition: a scored star redraws (up to 8 times) until its donor is a scored star; if none, q = 0.
Modes: std (200) -> per-group mean, sd, 2nd-largest; maxt (1000) -> maxima; dry (50, seeds 1..50); real; fakereal.
Usage: d20_run.py <mode> <run_dir> [count]   (run_dir holds d20prep.npz and params.json from d20_prep.py)
Null realisation r of phase p uses numpy default_rng([20, p, r]) (p: std 1, maxt 2, dry 3)."""
import os, sys, json, time
import numpy as np
import scipy.sparse as sp
MODE, RUN = sys.argv[1], os.path.expanduser(sys.argv[2]); COUNT = int(sys.argv[3]) if len(sys.argv) > 3 else None
PAR = json.load(open(os.path.join(RUN, "params.json"))); Z = np.load(os.path.join(PAR["d18_prep"], "prep.npz")); Q = np.load(os.path.join(RUN, "d20prep.npz"))
D18P = json.load(open(os.path.join(PAR["d18_prep"], "params.json"))); POOL_MIN = D18P["pool_min"]
KS = (16, 32, 64)
VALID = Q["valid"]; Q0 = np.where(VALID, Q["q"], 0.0); W0 = np.where(VALID, Q["w"], 0.0)
XYZ, RSTAR = Z["xyz"].astype("f8"), Z["r_star"].astype("f8"); IDX = Z["idx"]; NS = len(Q0); NG = IDX.shape[0]
N2O, N2LO, N2HI = Z["n2_order"], Z["n2_lo"].astype(np.int64), Z["n2_hi"].astype(np.int64)
N1P, N1I = Z["n1_indptr"], Z["n1_ind"]; N1S = np.diff(N1P)
ROWS = {}; AMAT = {}; DEN = {}
for k in KS:
    for s in (1, 2, 3):
        rows = np.where((Z["strat%d" % k] == s) & Q["el%d" % k])[0]; ROWS[(k, s)] = rows
        if len(rows):
            mem = IDX[rows, :k]; W = W0[mem]
            AMAT[(k, s)] = sp.csr_matrix((W.ravel(), mem.ravel(), np.arange(0, mem.size + 1, k)), shape=(len(rows), NS))
            DEN[(k, s)] = np.sqrt((W * W).sum(axis=1))
KEYS = ["%d_%s%d" % (s, side, k) for s in (1, 2, 3) for side in "gh" for k in KS if len(ROWS[(k, s)])]


def draw_n2(rng):
    don = np.arange(NS); size = N2HI - N2LO; todo = np.where(size - 1 >= POOL_MIN)[0]
    for _ in range(8):
        if not len(todo):
            break
        cand = N2O[N2LO[todo] + np.floor(rng.random(len(todo)) * size[todo]).astype(np.int64)]
        d = np.sqrt(((XYZ[cand] - XYZ[todo]) ** 2).sum(axis=1))
        good = (cand != todo) & (d > 3.0 * RSTAR[todo]) & (VALID[cand] | ~VALID[todo])
        don[todo[good]] = cand[good]; todo = todo[~good]
    return don, todo


def draw_n1(rng):
    don = np.arange(NS); todo = np.where(N1S >= POOL_MIN)[0]
    for _ in range(8):
        if not len(todo):
            break
        cand = N1I[N1P[todo] + np.floor(rng.random(len(todo)) * N1S[todo]).astype(np.int64)]
        good = VALID[cand] | ~VALID[todo]
        don[todo[good]] = cand[good]; todo = todo[~good]
    return don, todo


def score(qv):
    """qv: {stratum: q vector}; returns {(k): array over all groups} of the statistic G (NaN where not scored)"""
    R = {k: np.full(NG, np.nan) for k in KS}
    for (k, s), rows in ROWS.items():
        if len(rows):
            R[k][rows] = -(AMAT[(k, s)] @ qv[s]) / DEN[(k, s)]
    return R


def realisation(phase, r):
    rng = np.random.default_rng([20, phase, r])
    d1, t1 = draw_n1(rng); q1 = Q0[d1]; q1[t1] = 0.0
    d2, t2 = draw_n2(rng); q2 = Q0[d2]; q2[t2[VALID[t2]]] = 0.0
    return score({1: q1, 2: q2, 3: q2}), len(t1), len(t2)


def zscore(R, S):
    out = {}
    for k in KS:
        z = (R[k] - S["mu%d" % k]) / S["sd%d" % k]; z[~(S["sd%d" % k] > 0)] = np.nan; out[k] = z
    return out


def maxima(Zs):
    per = {}
    for (k, s), rows in ROWS.items():
        if len(rows):
            z = Zs[k][rows]
            per["%d_g%d" % (s, k)] = float(np.nanmax(z)); per["%d_h%d" % (s, k)] = float(np.nanmax(-z))
    return per


def main():
    t0 = time.time()
    if MODE == "std":
        n = COUNT or 200; X = {k: np.empty((n, NG), np.float32) for k in KS}
        for r in range(n):
            R, a, b = realisation(1, r)
            for k in KS:
                X[k][r] = R[k]
            if r % 50 == 0:
                print("std", r + 1, "of", n, "%.0f s" % (time.time() - t0), "undrawn N1", a, "N2", b, flush=True)
        S = {}
        for k in KS:
            S["mu%d" % k] = X[k].mean(axis=0, dtype=np.float64); S["sd%d" % k] = X[k].std(axis=0, ddof=1, dtype=np.float64)
            S["q99_%d" % k] = np.sort(X[k], axis=0)[-2]
        np.savez(os.path.join(RUN, "std.npz"), **S); print("STD DONE", n, "%.0f s" % (time.time() - t0), flush=True); return
    S = dict(np.load(os.path.join(RUN, "std.npz")))
    if MODE in ("maxt", "dry"):
        phase = 2 if MODE == "maxt" else 3; n = COUNT or (1000 if MODE == "maxt" else 50)
        seeds = list(range(n)) if MODE == "maxt" else list(range(1, n + 1)); pers = []; g1 = None
        gmax = {k: np.full(NG, -np.inf, np.float32) for k in KS}
        for i, r in enumerate(seeds):
            R, _, _ = realisation(phase, r); Zs = zscore(R, S); per = maxima(Zs); per["r"] = r; pers.append(per)
            if MODE == "maxt":
                for k in KS:
                    np.fmax(gmax[k], Zs[k], out=gmax[k])
            elif r == 1:
                g1 = {}
                for (k, s), rows in ROWS.items():
                    if len(rows) >= 200:
                        g1["%d_g%d" % (s, k)] = [int(len(rows)), float(np.mean(R[k][rows] > S["q99_%d" % k][rows]))]
            if i % 100 == 0:
                print(MODE, i + 1, "of", n, "%.0f s" % (time.time() - t0), flush=True)
        if MODE == "maxt":
            np.savez(os.path.join(RUN, "maxt_groupmax.npz"), **{"g%d" % k: v for k, v in gmax.items()})
            json.dump({"per_stat": pers, "n": len(pers)}, open(os.path.join(RUN, "maxt.json"), "w")); print("MAXT DONE %.0f s" % (time.time() - t0), flush=True)
        else:
            json.dump({"per_stat": pers, "g1": g1}, open(os.path.join(RUN, "dry.json"), "w")); print("DRY DONE %.0f s" % (time.time() - t0), flush=True)
        return
    if MODE in ("real", "fakereal"):
        if MODE == "fakereal":
            rng = np.random.default_rng([20, 3, 999])   # test of the reporting chain only: a null realisation stands in for the catalogue
            d1, t1 = draw_n1(rng); q1 = Q0[d1]; q1[t1] = 0.0
            d2, t2 = draw_n2(rng); q2 = Q0[d2]; q2[t2[VALID[t2]]] = 0.0
            QU = {1: q1, 2: q2, 3: q2}; R = score(QU)
        else:
            if not (os.path.exists(os.path.join(RUN, "SEALED_OK")) and os.path.exists(os.path.join(RUN, "GATES_OK"))):
                sys.exit("REFUSED: the registration is not sealed or the gates have not passed")
            QU = {1: Q0, 2: Q0, 3: Q0}; R = score(QU)
        Zs = zscore(R, S); per = maxima(Zs)
        np.savez(os.path.join(RUN, "real.npz"), **{"z%d" % k: Zs[k] for k in KS}, **{"x%d" % k: R[k] for k in KS}, **{"q%d" % s: QU[s] for s in (1, 2, 3)})
        json.dump({"per_stat": per, "fake": MODE == "fakereal"}, open(os.path.join(RUN, "real.json"), "w")); print("REAL DONE %.0f s" % (time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
