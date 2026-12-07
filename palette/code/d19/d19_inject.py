#!/usr/bin/env python3
"""D19 sensitivity: patterns written into real groups, scored exactly as the data (run only after mode real).
Usage: d19_inject.py <prep_dir> <run_dir> <label>. For each stratum with >= 200 groups, each k and each pattern:
20 random eligible groups (not > 0 catalogued-cluster members), m of the k members overwritten, 5 draws.
A draw is recovered if at least 10 of its 20 groups exceed the family threshold. DEPTH = the smallest m from which
every larger m is also recovered in all 5 draws. Seeds: default_rng([19, 4, stratum, k])."""
import os, sys, json, math
import numpy as np
PREP, RUN, LABEL = sys.argv[1], sys.argv[2], sys.argv[3]
sys.argv = ["d19_run.py", "inject", PREP, RUN, "1"]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import d19_run as D
RUN = os.path.expanduser(RUN)
assert os.path.exists(os.path.join(RUN, "real.json")), "run mode real first"
S = dict(np.load(os.path.join(RUN, "std.npz")))
mx = json.load(open(os.path.join(RUN, "maxt.json")))
import d19_balance as B
cal, fs_null, thr, zthr = B.thresholds(mx["per_stat"])
if os.environ.get("D19_FAKE"):
    # test mode: the background is a null realisation, never the real values
    d2, _ = D.draw_n2(np.random.default_rng([19, 3, 999]))
    D.P0_, D.U0_, D.E0_, D.V0_ = D.P0_[d2], D.U0_[d2], D.E0_[d2], D.V0_[d2]
Z = D.Z; L = []
def out(*a):
    L.append(" ".join(str(x) for x in a)); print(L[-1], flush=True)
out("D19 SENSITIVITY", LABEL, "thresholds", thr)
MS = (6, 8, 12, 16, 24, 32, 48, 64)
for st in (1, 2):
    for k in D.KS:
        rows_all = D.ROWS[(k, st)]
        rows_all = rows_all[Z["fcl%d" % k][rows_all] == 0]
        if len(rows_all) < 200:
            continue
        rng = np.random.default_rng([19, 4, st, k])
        res = {}
        for pat in ("unison", "period comb", "frequency comb", "order a ramp", "order a alternation", "stability"):
            for m in [x for x in MS if x <= k]:
                rec = []
                for draw in range(5):
                    rows = rng.choice(rows_all, 20, replace=False)
                    mem = D.IDX[rows, :k]
                    P = D.P0_[mem].copy(); u = D.U0_[mem].copy(); e = D.E0_[mem]; v = D.V0_[mem].copy()
                    sel = np.argsort(rng.random((20, k)), axis=1)[:, :m]          # which members are overwritten
                    es = np.take_along_axis(e, sel, axis=1); noise = rng.standard_normal((20, m)) * es
                    if pat == "unison":
                        u0 = rng.choice(D.U0_, 20)[:, None]
                        np.put_along_axis(u, sel, u0 + noise / math.log(10), axis=1)
                        x = D.unison(np.sort(u, axis=1), D.W_UNI); key = "a"; fam = "P%d" % st
                    elif pat in ("period comb", "frequency comb"):
                        n = rng.integers(2, 11, (20, m))
                        newP = (2.0 * n if pat == "period comb" else 60.0 / n) * (1 + noise)
                        np.put_along_axis(P, sel, newP, axis=1)
                        if pat == "period comb":
                            x, _ = D.comb_direct(P, e, D.in_spike(P), D.GB, False, D.BOK_B); key = "b"
                        else:
                            x, _ = D.comb_direct(P, e, D.in_spike(P), D.GQ, True, D.BOK_Q); key = "c"
                        fam = "P%d" % st
                    elif pat.startswith("order a"):
                        O = D.OA[k][rows]                                        # star indices in readout order
                        uu = D.U0_.copy()
                        for g in range(20):
                            chosen = np.sort(sel[g])                             # positions in the readout order
                            stars = O[g, chosen]
                            val = np.linspace(-0.2, 0.2, m) if pat.endswith("ramp") else 0.2 * (-1.0) ** np.arange(m)
                            uu[stars] = val + rng.standard_normal(m) * D.E0_[stars] / math.log(10)
                            x_g, _ = D.serial(uu, O[g:g + 1])
                            if g == 0:
                                x = np.zeros(20, np.float32)
                            x[g] = x_g[0]
                            uu[stars] = D.U0_[stars]
                        x[~D.OKA[k][rows]] = np.nan; key = "la"; fam = "P%d" % st
                    else:
                        np.put_along_axis(v, sel, 0.05, axis=1)
                        x = -(v - 0.5).sum(axis=1) * math.sqrt(12.0 / k); key = "t2"; fam = "T2%d" % st
                    z = (x - S["mu_%s%d" % (key, k)][rows]) / S["sd_%s%d" % (key, k)][rows]
                    ok = np.isfinite(z)
                    rec.append(bool(ok.sum() >= 10 and (z[ok] > zthr.get("%d_%s%d" % (st, key, k), np.inf)).sum() >= 10))
                res[(pat, m)] = rec
            ms = [x for x in MS if x <= k]
            good = [all(res[(pat, m)]) for m in ms]
            depth = None
            for i in range(len(ms)):
                if all(good[i:]):
                    depth = ms[i]; break
            out("  %s k=%2d %-20s recovered draws per m %s -> DEPTH m = %s" % (
                {1: "N1", 2: "N2"}[st], k, pat, {m: sum(res[(pat, m)]) for m in ms}, depth if depth else "not reached"))
open(os.path.join(RUN, "D19_SENSITIVITY_%s.txt" % LABEL), "w").write("\n".join(L) + "\n")
