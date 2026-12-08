#!/usr/bin/env python3
"""D20 sensitivity: grey members written into real groups, scored exactly as the data (run only after mode real).
Usage: d20_inject.py <run_dir> <label>. For each stratum (N1, N2) with >= 200 scored groups free of catalogued-cluster
members and each k: 20 random such groups, m of the k members overwritten, 5 draws. Patterns: 'grey' (the member's index
moved down by its cell median: c' = c - cell median, its own noise kept) and 'half grey' (moved down by half the cell
median). The new q is the normal score of the new z among the cell's real z values. A draw is recovered if at least 10
of its 20 groups exceed the per-key z threshold of family K. DEPTH = the smallest m from which every larger m is also
recovered in all 5 draws. Seeds: default_rng([20, 4, stratum, k])."""
import os, sys, json
import numpy as np
from scipy.stats import norm
RUN, LABEL = sys.argv[1], sys.argv[2]
sys.argv = ["d20_run.py", "inject", RUN]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import d20_run as D, d20_balance as B
RUN = os.path.expanduser(RUN)
assert os.path.exists(os.path.join(RUN, "real.json")), "run mode real first"
S = dict(np.load(os.path.join(RUN, "std.npz"))); mx = json.load(open(os.path.join(RUN, "maxt.json")))
cal, fs_null, thr, zthr = B.thresholds(mx["per_stat"])
Q = D.Q; Z = D.Z; src = np.arange(D.NS)
if os.environ.get("D20_FAKE"):
    src, _ = D.draw_n2(np.random.default_rng([20, 3, 999]))      # test mode: the background is a null realisation
    src = np.where(D.VALID[src] | ~D.VALID, src, np.arange(D.NS))
zb = Q["z"][src]; shift = (Q["cm"] / Q["tot"])[src]; cellb = Q["cell"][src]; qb = D.Q0[src]
cells = Q["cells"]; zsort = Q["zsort"]; zptr = Q["zptr"]


def newq(stars, frac):
    """q of the given stars after moving their index down by frac x cell median"""
    out = np.zeros(len(stars))
    for i, s in enumerate(stars):
        if not D.VALID[s] or cellb[s] < 0:
            continue
        ci = np.searchsorted(cells, cellb[s]); zz = zsort[zptr[ci]:zptr[ci + 1]]
        out[i] = norm.ppf((np.searchsorted(zz, zb[s] - frac * shift[s]) + 0.5) / (len(zz) + 1.0))
    return out


L = []
def out(*a):
    L.append(" ".join(str(x) for x in a)); print(L[-1], flush=True)
out("D20 SENSITIVITY", LABEL, "(STAND-IN BACKGROUND)" if os.environ.get("D20_FAKE") else "", "| balanced thresholds", {f: thr[f] for f in ("K1", "K2")})
MS = (4, 6, 8, 12, 16, 24, 32, 48, 64)
for st in (1, 2):
    for k in D.KS:
        rows_all = D.ROWS[(k, st)]; rows_all = rows_all[Z["fcl%d" % k][rows_all] == 0]; key = "%d_g%d" % (st, k)
        if len(rows_all) < 200 or key not in zthr:
            continue
        rng = np.random.default_rng([20, 4, st, k])
        for pat, frac in (("grey", 1.0), ("half grey", 0.5)):
            res = {}
            for m in [x for x in MS if x <= k]:
                rec = []
                for draw in range(5):
                    rows = rng.choice(rows_all, 20, replace=False); mem = D.IDX[rows, :k]; w = D.W0[mem]; q = qb[mem].copy()
                    sel = np.argsort(rng.random((20, k)), axis=1)[:, :m]
                    for g in range(20):
                        q[g, sel[g]] = newq(mem[g, sel[g]], frac)
                    x = -(w * q).sum(axis=1) / np.sqrt((w * w).sum(axis=1))
                    z = (x - S["mu%d" % k][rows]) / S["sd%d" % k][rows]; ok = np.isfinite(z)
                    rec.append(bool(ok.sum() >= 10 and (z[ok] > zthr[key]).sum() >= 10))
                res[m] = rec
            ms = [x for x in MS if x <= k]; good = [all(res[m]) for m in ms]; depth = None
            for i in range(len(ms)):
                if all(good[i:]):
                    depth = ms[i]; break
            out("  %s k=%2d %-10s recovered draws per m %s -> DEPTH m = %s" % ({1: "N1", 2: "N2"}[st], k, pat, {m: sum(res[m]) for m in ms}, depth if depth else "not reached"))
open(os.path.join(RUN, "D20_SENSITIVITY_%s.txt" % LABEL), "w").write("\n".join(L) + "\n")
