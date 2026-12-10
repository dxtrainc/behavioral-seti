#!/usr/bin/env python3
"""D22 exploratory check (NOT in the draft of 2026-12-09): a null that keeps the footprint on the sky.
Sky pool of a star = scored sample stars within SEP degrees of it, G within 1.5 mag, distance from us differing by more
than 150 ly. A 'generation' replaces every member by a random star of its sky pool.
  generation 1 = sky-pool draw of a real N1 group (the real members' values are never scored);
  generation 2, 3 = the same step applied again.
If the statistic does not depend on this small widening, the mean S of generations 1, 2 and 3 agree and the z of
generation-1 sets against 200 generation-2 draws of their own is centred on 0. Only then could sky-pool draws serve as
the null for real groups (generation 0).
Usage: d22_scr2.py <run_dir> <nproc> [SEP, default 1.5]"""
import os, sys, numpy as np
RUN, NP_ = sys.argv[1], int(sys.argv[2]); SEP = float(sys.argv[3]) if len(sys.argv) > 3 else 1.5
sys.argv = ["d22_run.py", "scr", RUN]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import d22_run as D
from multiprocessing import Pool
from scipy.spatial import cKDTree
RUN = os.path.expanduser(RUN); Z = D.Z; NS = D.NS; NSET = 2000; NNULL = 200; L = []
def out(*a):
    L.append(" ".join(str(x) for x in a)); print(L[-1], flush=True)
XYZ = Z["xyz"].astype("f8"); DIST = np.linalg.norm(XYZ, axis=1); U = XYZ / DIST[:, None]; G = Z["g"]; IDX = D.IDX
UIDX = np.where(D.SCORED)[0]; TU = cKDTree(U[UIDX]); nbr = TU.query_ball_point(U, 2 * np.sin(np.radians(SEP) / 2)); ind = []; ptr = [0]
for i in range(NS):
    nb = UIDX[nbr[i]]; nb = nb[(nb != i) & (np.abs(DIST[nb] - DIST[i]) > 150) & (np.abs(G[nb] - G[i]) <= 1.5)]; ind.append(nb); ptr.append(ptr[-1] + len(nb))
SP_I = np.concatenate(ind).astype(np.int64); SP_P = np.array(ptr, np.int64); SP_N = np.diff(SP_P); del nbr, ind
out("D22 EXPLORATORY: FOOTPRINT-KEEPING NULL | run", os.path.basename(RUN.rstrip("/")), "| common mode", D.PAR.get("cm"), "| sky pool radius %.1f deg" % SEP)
out("sky pool size: percentiles 5/25/50/75/95", np.percentile(SP_N, [5, 25, 50, 75, 95]).astype(int).tolist(), "| stars with an empty pool: %.1f%%" % (100 * np.mean(SP_N == 0)))


def gen(src, rng):
    """one generation: src (array of star indices, NS = none) -> replaced"""
    s = np.asarray(src); o = np.full(s.shape, NS, np.int64); ok = s < NS; si = s[ok]; has = SP_N[si] > 0; pick = np.full(len(si), NS, np.int64)
    pick[has] = SP_I[SP_P[si[has]] + np.floor(rng.random(int(has.sum())) * SP_N[si[has]]).astype(np.int64)]; o[ok] = pick; return o


rng = np.random.default_rng([22, 7, 1]); G1 = {}; G2 = {}; G3 = {}
for k in D.KS:
    rows = rng.choice(D.ROWS[k], NSET, replace=False); G1[k] = gen(IDX[rows, :k], rng); G2[k] = gen(G1[k], rng); G3[k] = gen(G2[k], rng)
    out("k=%d: members kept per set, generation 1/2/3: %.1f / %.1f / %.1f" % (k, (G1[k] < NS).sum(axis=1).mean(), (G2[k] < NS).sum(axis=1).mean(), (G3[k] < NS).sum(axis=1).mean()))


def null(r):
    rg = np.random.default_rng([22, 8, r]); res = {}
    for k in D.KS:
        s = D.stat_members(gen(G1[k], rg))
        for W in D.WS:
            res[(k, W)] = s[W].astype(np.float32)
    return res


with Pool(NP_) as p:
    NUL = p.map(null, range(NNULL), chunksize=1)
for k in D.KS:
    s1, s2, s3 = D.stat_members(G1[k]), D.stat_members(G2[k]), D.stat_members(G3[k])
    for W in D.WS:
        X = np.array([n_[(k, W)] for n_ in NUL], "f8"); mu = np.nanmean(X, axis=0); sd = np.nanstd(X, axis=0, ddof=1); z = (s1[W] - mu) / sd; ok = np.isfinite(z) & (sd > 0); z = z[ok]
        q2 = np.sort(np.where(np.isfinite(X), X, -np.inf), axis=0)[-2][ok]
        out("   k=%2d W=%.1f d: mean S generation 1 / 2 / 3: %+.3f / %+.3f / %+.3f (+- %.3f) | generation 1 against generation-2 null: mean z %+.3f +- %.3f | sd of z %.3f | z > 3: %.2f%% | above the null's 2nd-largest: %.2f%% (1.0%% expected)"
            % (k, W, np.nanmean(s1[W]), np.nanmean(s2[W]), np.nanmean(s3[W]), np.nanstd(s1[W]) / np.sqrt(NSET), z.mean(), z.std() / np.sqrt(len(z)), z.std(), 100 * np.mean(z > 3), 100 * np.mean(s1[W][ok] > q2)))
open(os.path.join(RUN, "EXPLORE_FOOTPRINT_NULL_%g.txt" % SEP), "w").write("\n".join(L) + "\n")
