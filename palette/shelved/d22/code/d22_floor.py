#!/usr/bin/env python3
"""D22 pre-seal check 8.1: the floor after common-mode removal. Pairs of stars MORE than 300 ly apart in space only.
For each combination (R, tau, minimum references): y = x - c (transits with fewer references dropped), and the mean
product of y of the two stars by separation on the sky and time difference. The same pairs of stars for every combination.
Pair classes: 'G within 1 mag' (each star's transits are among the other's references) and 'G more than 1 mag apart'
(they are not; this is the situation of two true neighbours, which are excluded from each other's references).
Usage: d22_floor.py <nproc> [centres per separation bin] [common-mode file, default cm_K.npz] [output name]"""
import os, sys, numpy as np
from multiprocessing import Pool
from scipy.spatial import cKDTree
import d22_lib as B
BINS = ((0, 0.5), (0.5, 2), (2, 5), (5, 10)); DT = ((0, 0.02), (0.02, 0.1), (0.1, 0.5), (0.5, 2.0), (2, 20)); NREF = (10, 20)
if __name__ == "__main__":
    NP = int(sys.argv[1]); NCEN = int(sys.argv[2]) if len(sys.argv) > 2 else 20000; L = []
    def out(*a):
        L.append(" ".join(str(x) for x in a)); print(L[-1], flush=True)
    Z = B.geom(); E = B.epochs(); CMF = sys.argv[3] if len(sys.argv) > 3 else "cm_K.npz"; OUTF = sys.argv[4] if len(sys.argv) > 4 else "PRESEAL_8_1_FLOOR.txt"; C = np.load(os.path.join(B.DIR, CMF)); MED, CNT = C["med"], C["cnt"]; COMBOS = [tuple(c) for c in C["combos"]]
    t, x, ptr = E["t"], E["x"], E["ptr"]; NS = len(ptr) - 1; XYZ = Z["xyz"].astype("f8"); U = XYZ / np.linalg.norm(XYZ, axis=1)[:, None]; TU = cKDTree(U); G = Z["g"]
    rng = np.random.default_rng(2202); PAIRS = {}
    for cls in ("near", "far"):
        for lo, hi in BINS:
            pp = []
            for i in rng.choice(NS, NCEN, replace=False):
                nb = np.array(TU.query_ball_point(U[i], 2 * np.sin(np.radians(hi) / 2))); sep = np.degrees(np.arccos(np.clip(U[nb] @ U[i], -1, 1))); dg = np.abs(G[nb] - G[i])
                nb = nb[(sep >= lo) & (sep < hi) & (nb != i) & (np.linalg.norm(XYZ[nb] - XYZ[i], axis=1) > 300) & ((dg <= 1) if cls == "near" else (dg > 1))]
                if len(nb):
                    pp.append((i, nb[rng.integers(len(nb))]))
            PAIRS[(cls, lo, hi)] = pp
    VAR = [("none", None, 0)] + [(c, ci, nr) for ci, c in enumerate(COMBOS) for nr in NREF]

    def work(v):
        name, ci, nr = v
        y = x if ci is None else np.where(CNT[ci] >= nr, x - MED[ci], np.nan)
        res = {"kept": float(np.isfinite(y).sum() / np.isfinite(x).sum()), "var": float(np.nanvar(y))}
        for key, pp in PAIRS.items():
            acc = np.zeros((len(DT), 3))
            for i, j in pp:
                a0, a1, b0, b1 = ptr[i], ptr[i + 1], ptr[j], ptr[j + 1]; ga, gb = np.isfinite(y[a0:a1]), np.isfinite(y[b0:b1])
                if not ga.any() or not gb.any():
                    continue
                d = np.abs(t[a0:a1][ga][:, None] - t[b0:b1][gb][None, :]); pr = y[a0:a1][ga][:, None] * y[b0:b1][gb][None, :]
                for n, (d0, d1) in enumerate(DT):
                    m = (d >= d0) & (d < d1); q = pr[m]; acc[n] += (q.sum(), (q * q).sum(), q.size)
            res[key] = acc
        return v, res

    with Pool(NP) as p:
        R = p.map(work, VAR, chunksize=1)
    out("D22 PRE-SEAL CHECK 8.1: FLOOR AFTER COMMON-MODE REMOVAL | pairs of stars more than 300 ly apart | %d centres per separation bin | common-mode file %s" % (NCEN, CMF))
    out("columns: time difference (d) " + " | ".join("%g-%g" % d for d in DT) + " ; values are the mean product x 1000 (+- error)")
    summ = []
    for (name, ci, nr), res in R:
        lab = "no removal" if ci is None else "R %g deg, tau %g d, >= %d references" % (name[0], name[1], nr)
        out("\n%s | transits kept %.1f%% | variance of y %.3f" % (lab, 100 * res["kept"], res["var"])); worst = {}
        for cls in ("near", "far"):
            w = 0.0
            for lo, hi in BINS:
                a = res[(cls, lo, hi)]; n = np.maximum(a[:, 2], 1); mean = 1000 * a[:, 0] / n; err = 1000 * np.sqrt(a[:, 1]) / n
                out("   %-22s sep %3g-%-3g deg: " % ("G within 1 mag" if cls == "near" else "G more than 1 mag apart", lo, hi) + " | ".join("%+6.1f +- %4.1f" % (m_, e_) for m_, e_ in zip(mean, err)))
                w = max(w, float(np.max(np.abs(mean[:4]))))
            worst[cls] = w
        summ.append((lab, res["kept"], worst["near"], worst["far"]))
    out("\nSUMMARY (largest |mean product| x 1000 over separations 0-10 deg and time differences 0-2 d; limit 5)")
    for lab, kept, wn, wf in summ:
        out("   %-44s kept %5.1f%% | G within 1 mag: %5.1f | G more than 1 mag apart: %5.1f | %s" % (lab, 100 * kept, wn, wf, "within the limit" if max(wn, wf) <= 5 else "ABOVE the limit"))
    open(os.path.join(B.DIR, OUTF), "w").write("\n".join(L) + "\n")
