#!/usr/bin/env python3
"""Check of tmax() against a brute-force search on the null maps (no real map is read). Usage: d21b_check.py <maps_dir>"""
import os, sys, numpy as np
from scipy.spatial import cKDTree
import d21b_lib as LB
MD = os.path.expanduser(sys.argv[1]); M = {a: np.load(os.path.join(MD, "maps_%s_1.npz" % a)) for a in ("d18", "d19", "d20")}
X = {a: M[a]["xyz"] for a in M}; worst = 0.0; n = 0
PR = {(a, b): cKDTree(X[a]).sparse_distance_matrix(cKDTree(X[b]), LB.RADIUS, output_type="coo_matrix") for a, b in LB.COMBOS[:3]}
print("pairs of centres within %.0f ly:" % LB.RADIUS, {"-".join(k): v.nnz for k, v in PR.items()})
for r in range(10):
    E = {a: M[a]["e_null"][r].astype("f8") for a in M}
    for a, b in LB.COMBOS[:3]:
        bf = np.minimum(E[a][PR[(a, b)].row], E[b][PR[(a, b)].col]).max(); worst = max(worst, abs(bf - LB.tmax([X[a], X[b]], [E[a], E[b]]))); n += 1
    # triple: brute force through the d18-d19 pairs and the d20 neighbours of both
    p = PR[("d18", "d19")]; T20 = cKDTree(X["d20"]); best = -np.inf; o = np.argsort(-np.minimum(E["d18"][p.row], E["d19"][p.col]))
    for q in o:
        v = min(E["d18"][p.row[q]], E["d19"][p.col[q]])
        if v <= best:
            break
        c = np.array(T20.query_ball_point(X["d18"][p.row[q]], LB.RADIUS), int)
        if len(c):
            c = c[((X["d20"][c] - X["d19"][p.col[q]]) ** 2).sum(axis=1) <= LB.RADIUS ** 2]
        if len(c):
            best = max(best, min(v, E["d20"][c].max()))
    worst = max(worst, abs(best - LB.tmax([X[a] for a in LB.COMBOS[3]], [E[a] for a in LB.COMBOS[3]]))); n += 1
print("tmax against brute force: %d comparisons, largest difference %.2e -> %s" % (n, worst, "PASS" if worst < 1e-9 else "FAIL"))
