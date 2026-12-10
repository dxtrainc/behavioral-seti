#!/usr/bin/env python3
"""D21 part B, step 2: cross-study coincidence. Usage: d21b_pair.py <dry|real> <maps_dir> <out_dir> <stratum 1|2> <nproc>
dry : each of the dry maps of the three studies stands in for its real map (gate G2 when the maps were made with
      dry_start 0; a rehearsal otherwise). The real maps are not read.
real: the real maps. Refuses unless <out_dir>/SEALED_OK and <out_dir>/GATES_OK exist."""
import os, sys, json, time, numpy as np
from multiprocessing import Pool
from scipy.stats import kstest
import d21b_lib as LB
MODE, MD, OUT, ST, NPROC = sys.argv[1], os.path.expanduser(sys.argv[2]), os.path.expanduser(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
os.makedirs(OUT, exist_ok=True); L = []
def out(*a):
    L.append(" ".join(str(x) for x in a)); print(L[-1], flush=True)
if MODE == "real" and not (os.path.exists(os.path.join(OUT, "SEALED_OK")) and os.path.exists(os.path.join(OUT, "GATES_OK"))):
    sys.exit("REFUSED: the registration is not sealed or the gates have not passed")
M = {a: np.load(os.path.join(MD, "maps_%s_%d.npz" % (a, ST))) for a in ("d18", "d19", "d20")}
assert all(bool(m["g1_ok"]) for m in M.values()), "gate G1 failed for a study"
X = {a: m["xyz"] for a, m in M.items()}; EN = {a: m["e_null"].astype("f8") for a, m in M.items()}
ED = {a: m["e_dry"].astype("f8") for a, m in M.items()} if MODE == "dry" else None
ER = {a: m["e_real"].astype("f8") for a, m in M.items()} if MODE == "real" else None
def job(a):
    d, ci = a; er = ER if d < 0 else {s: ED[s][d] for s in ED}
    return (d, ci) + LB.pvalue(LB.COMBOS[ci], X, er, EN)
def main():
    t0 = time.time(); stn = {1: "N1 (local-sky controls)", 2: "N2 (scan-matched; description only)"}[ST]
    out("D21 PART B", MODE, "| stratum", stn, "| centres", {a: len(X[a]) for a in X}, "| null maps", {a: len(EN[a]) for a in EN}, "| radius %.0f ly" % LB.RADIUS)
    nd = len(next(iter(ED.values()))) if MODE == "dry" else 0
    jobs = [(d, ci) for d in (range(nd) if MODE == "dry" else [-1]) for ci in range(len(LB.COMBOS))]
    with Pool(NPROC) as pool:
        res = pool.map(job, jobs, chunksize=1)
    if MODE == "dry":
        P = np.array([r[3] for r in res]); T = np.array([r[2] for r in res]); n_low = int((P < LB.ALPHA).sum())
        ks2 = kstest(P, "uniform").pvalue; ks1 = kstest(P, "uniform", alternative="greater").pvalue
        out("dry runs %d (phase-3 seeds %d..%d) | p-values %d | below %.4f: %d | below 0.05: %d | below 0.5: %d" % (
            nd, int(M["d18"]["dry_start"]) + 1, int(M["d18"]["dry_start"]) + nd, len(P), LB.ALPHA, n_low, int((P < 0.05).sum()), int((P < 0.5).sum())))
        for ci, c in enumerate(LB.COMBOS):
            pc = P[ci::len(LB.COMBOS)]; out("   %-12s median T %.3f | p: median %.3f | below 0.05: %d of %d" % ("-".join(c), np.median(T[ci::len(LB.COMBOS)]), np.median(pc), int((pc < 0.05).sum()), len(pc)))
        out("KS against uniform: two-sided p = %.3g | one-sided (p-values too small) p = %.3g" % (ks2, ks1))
        ok = ks1 > 0.01 and n_low <= 2
        out("G2 (not too many small p: one-sided KS p > 0.01 and at most 2 below %.4f): %s" % (LB.ALPHA, "PASS" if ok else "FAIL"))
        json.dump({"p": P.tolist(), "T": T.tolist(), "ks_two": ks2, "ks_one": ks1, "ok": bool(ok)}, open(os.path.join(OUT, "dry_%d.json" % ST), "w"))
    else:
        S = {}
        for d, ci, T, p in res:
            c = LB.COMBOS[ci]; _, arg = LB.tmax([X[a] for a in c], [ER[a] for a in c], where=True)
            out("%-12s T %.3f | p %.4f | %s" % ("-".join(c), T, p, ("ABOVE THRESHOLD: A LEAD" if ST == 1 else "below 0.0025 (description only)") if p < LB.ALPHA else "below threshold"))
            if arg:
                out("   strongest place: " + " | ".join("%s centre %d e %.3f" % (a, int(M[a]["sid"][i]), ER[a][i]) for a, i in zip(c, arg)))
            S["-".join(c)] = {"T": T, "p": p, "centres": [int(M[a]["sid"][i]) for a, i in zip(c, arg)] if arg else None}
        json.dump(S, open(os.path.join(OUT, "real_%d.json" % ST), "w"), indent=1)
    out("%.0f s" % (time.time() - t0))
    open(os.path.join(OUT, "PARTB_%s_%d.txt" % (MODE.upper(), ST)), "w").write("\n".join(L) + "\n")
if __name__ == "__main__":
    main()
