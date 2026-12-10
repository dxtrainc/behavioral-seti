#!/usr/bin/env python3
"""D21 part B, step 3: sensitivity of the joint statistics (run only after mode real, or with D21_FAKE=1 on a null background).
Usage: d21b_inject.py <maps_dir> <out_dir> <nproc>
For each of the four statistics: 5 random places = one N1 group centre per study, mutually within 30 ly, each a group at
k = 16 and 32 with no catalogued-cluster member. For m = 4, 6, 8, 12, 16, 24: m members of each study's group (k = 16 for
m <= 16, else 32) are overwritten: D18 and D19 with one shared period for class (each star's own period error) and high
stability, D20 with 'grey', as the sealed injection scripts. All N1 groups are rescored, the maps rebuilt, and the
statistic's p computed as for the data. Recovered: p < 0.0025. DEPTH = the smallest m from which every larger m is
recovered in at least 4 of the 5 places. Also recorded: whether the injected centre alone reaches e >= 1 in a study
(above that study's own sealed threshold). Seeds: default_rng([21, 4, statistic, place, m])."""
import os, sys, json, time, numpy as np
from multiprocessing import Pool
from scipy.spatial import cKDTree
import d21b_lib as LB
MD, OUT, NPROC = os.path.expanduser(sys.argv[1]), os.path.expanduser(sys.argv[2]), int(sys.argv[3]); FAKE = bool(os.environ.get("D21_FAKE")); L = []
def out(*a):
    L.append(" ".join(str(x) for x in a)); print(L[-1], flush=True)
assert FAKE or os.path.exists(os.path.join(OUT, "real_1.json")), "run mode real first"
NAMES = ("d18", "d19", "d20"); S = {a: LB.Study(a, 1) for a in NAMES}; M = {a: np.load(os.path.join(MD, "maps_%s_1.npz" % a)) for a in NAMES}
X = {a: S[a].xyz for a in NAMES}; EN = {a: M[a]["e_null"].astype("f8") for a in NAMES}
DON = {}; V0 = {}
for a in NAMES:
    if FAKE:
        don, zero = S[a].null_draw(3, 999)
    else:
        don, zero = np.arange(S[a].D.NS), None
    DON[a] = don; V0[a] = S[a].values(don, zero)
E0 = {a: S[a].emap(S[a].z_from(V0[a])) for a in NAMES}
MS = (4, 6, 8, 12, 16, 24)
def cands(a):
    s = S[a]; ok = np.isin(s.cols, s.rows[16]) & np.isin(s.cols, s.rows[32]) & (s.fcl[16][s.cols] == 0) & (s.fcl[32][s.cols] == 0); return np.where(ok)[0]
CA = {a: cands(a) for a in NAMES}
def places(combo, rng, n=5):
    T = [cKDTree(X[a][CA[a]]) for a in combo]; nb = T[0].query_ball_tree(T[1], 30.0); tup = []
    for i in rng.permutation(len(nb)):
        if not nb[i]:
            continue
        j = nb[i][rng.integers(len(nb[i]))]
        if len(combo) == 2:
            tup.append((CA[combo[0]][i], CA[combo[1]][j]))
        else:
            c = [x for x in T[2].query_ball_point(X[combo[0]][CA[combo[0]][i]], 30.0) if np.linalg.norm(X[combo[2]][CA[combo[2]][x]] - X[combo[1]][CA[combo[1]][j]]) <= 30.0]
            if not c:
                continue
            tup.append((CA[combo[0]][i], CA[combo[1]][j], CA[combo[2]][c[rng.integers(len(c))]]))
        if len(tup) == n:
            break
    return tup
def job(a):
    ci, pi, m, tup = a; combo = LB.COMBOS[ci]; rng = np.random.default_rng([21, 4, ci, pi, m]); k = 16 if m <= 16 else 32
    u0 = rng.choice(S["d18"].D.U0_); ER = dict(E0); alone = {}
    for s_, col in zip(combo, tup):
        st = S[s_]; mem = st.D.IDX[st.cols[col], :k]; stars = rng.choice(mem, m, replace=False)
        ER[s_] = st.emap(st.z_from(st.inject(V0[s_], DON[s_], stars, u0, rng))); alone[s_] = bool(ER[s_][col] >= 1.0)
    T, p = LB.pvalue(combo, X, ER, EN)
    return ci, pi, m, T, p, alone
def main():
    t0 = time.time(); out("D21 PART B SENSITIVITY", "(STAND-IN BACKGROUND: a null map of each study)" if FAKE else "", "| null maps", len(EN["d18"]))
    jobs = []
    for ci, combo in enumerate(LB.COMBOS):
        tp = places(combo, np.random.default_rng([21, 4, ci])); out("%-12s places found: %d" % ("-".join(combo), len(tp)))
        jobs += [(ci, pi, m, t) for pi, t in enumerate(tp) for m in MS]
    with Pool(NPROC) as pool:
        res = pool.map(job, jobs, chunksize=1)
    R = {}
    for ci, combo in enumerate(LB.COMBOS):
        rec = {m: sum(1 for r in res if r[0] == ci and r[2] == m and r[4] < LB.ALPHA) for m in MS}; npl = len({r[1] for r in res if r[0] == ci})
        al = {m: {s_: sum(1 for r in res if r[0] == ci and r[2] == m and r[5][s_]) for s_ in combo} for m in MS}; depth = None
        for i, m in enumerate(MS):
            if npl == 5 and all(rec[x] >= 4 for x in MS[i:]):
                depth = m; break
        out("%-12s recovered places (of %d) per m %s -> DEPTH m = %s" % ("-".join(combo), npl, rec, depth if depth else "not reached"))
        out("             places where the injected group alone reaches its own study's threshold, per m: %s" % al)
        R["-".join(combo)] = {"recovered": rec, "depth": depth, "alone": al}
    out("single-study depths for comparison (N1, unison): D18 12 / 16 / 24 at k = 16 / 32 / 64 (sealed sensitivity files)")
    json.dump(R, open(os.path.join(OUT, "inject%s.json" % ("_fake" if FAKE else "")), "w"), indent=1, default=int)
    out("%.0f s" % (time.time() - t0)); open(os.path.join(OUT, "PARTB_SENSITIVITY%s.txt" % ("_FAKE" if FAKE else "")), "w").write("\n".join(L) + "\n")
if __name__ == "__main__":
    main()
