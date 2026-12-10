#!/usr/bin/env python3
"""D22 pre-seal check 8.2: depth-scrambled sets. For a real N1 group, every member is replaced by a sample star close to it
on the sky (within SEP degrees, G within 1.5 mag) but at a different depth (distance from us differing by more than 150 ly),
scored, with a local-sky pool of its own. The set has the group's footprint on the sky but is not a group in space. It is
scored exactly as a group against the donor null (200 realisations of its own, default_rng([22, 5, r])).
If the null carries the instrument's correlations, the z of these sets is centred on 0 with unit scatter.
Control: sets made of one donor draw of the real group (must be centred by construction).
Usage: d22_scr.py <run_dir> <nproc> [seed, default 1]"""
import os, sys, json, numpy as np
RUN, NP_ = sys.argv[1], int(sys.argv[2]); SEED = int(sys.argv[3]) if len(sys.argv) > 3 else 1
sys.argv = ["d22_run.py", "scr", RUN]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import d22_run as D
from multiprocessing import Pool
from scipy.spatial import cKDTree
RUN = os.path.expanduser(RUN); Z = D.Z; NS = D.NS; SEP = 1.5; DDEPTH = 150.0; NSET = 2000; NNULL = 200; L = []
def out(*a):
    L.append(" ".join(str(x) for x in a)); print(L[-1], flush=True)
XYZ = Z["xyz"].astype("f8"); DIST = np.linalg.norm(XYZ, axis=1); U = XYZ / DIST[:, None]; G = Z["g"]
USABLE = D.SCORED & (D.N1S >= D.POOL_MIN); TU = cKDTree(U[USABLE]); UIDX = np.where(USABLE)[0]
rng = np.random.default_rng([22, 6, SEED]); SETS = {}; CTRL = {}
for k in D.KS:
    rows = rng.choice(D.ROWS[k], NSET, replace=False); S = np.full((NSET, k), NS, np.int64); sepr, seps, near = [], [], []
    for n, gi in enumerate(rows):
        mem = Z["idx"][gi, :k]; used = set(mem.tolist())
        for a, i in enumerate(mem):
            nb = UIDX[TU.query_ball_point(U[i], 2 * np.sin(np.radians(SEP) / 2))]
            nb = nb[(np.abs(DIST[nb] - DIST[i]) > DDEPTH) & (np.abs(G[nb] - G[i]) <= 1.5)]; nb = [j for j in nb if j not in used]
            if nb:
                j = nb[rng.integers(len(nb))]; S[n, a] = j; used.add(j)
        if n < 300:
            iu = np.triu_indices(k, 1); sepr.append(np.degrees(np.arccos(np.clip(U[mem] @ U[mem].T, -1, 1)))[iu]); m2 = S[n][S[n] < NS]
            if len(m2) > 1:
                iu2 = np.triu_indices(len(m2), 1); seps.append(np.degrees(np.arccos(np.clip(U[m2] @ U[m2].T, -1, 1)))[iu2]); near.append(np.linalg.norm(XYZ[m2][:, None] - XYZ[m2][None], axis=2)[iu2] < 120)
    fill = (S < NS).sum(axis=1); keep = fill >= 0.75 * k; SETS[k] = S[keep]
    CTRL[k] = D.draw(np.random.default_rng([22, 6, 1000 + SEED]))[Z["idx"][rows, :k]]
    out("k=%d: sets %d of %d with >= 75%% of members replaced (median members %d) | pair separation on the sky: real groups median %.2f deg, sets %.2f deg | pairs of a set closer than 120 ly in space: %.2f%%"
        % (k, int(keep.sum()), NSET, int(np.median(fill[keep])), np.median(np.concatenate(sepr)), np.median(np.concatenate(seps)), 100 * np.mean(np.concatenate(near))))


def null(r):
    don = np.append(D.draw(np.random.default_rng([22, 5, r])), NS); res = {}
    for nm, SS in (("set", SETS), ("ctrl", CTRL)):
        for k in D.KS:
            s = D.stat_members(don[SS[k]])
            for W in D.WS:
                res[(nm, k, W)] = s[W].astype(np.float32)
    return res


with Pool(NP_) as p:
    NUL = p.map(null, range(NNULL), chunksize=1)
out("D22 PRE-SEAL CHECK 8.2: DEPTH-SCRAMBLED SETS | run", os.path.basename(RUN.rstrip("/")), "| common mode", D.PAR.get("cm"), "| min references", D.PAR.get("nref"), "| seed", SEED)
out("limits: |mean z| < 0.1 and z > 3 in at most 0.5% (a normal null gives 0.13%; above the null's own 2nd-largest of 200: 1.0%)"); verdict = True
for nm, SS, lab in (("set", SETS, "depth-scrambled sets"), ("ctrl", CTRL, "control: donor draws of real groups")):
    out(lab)
    for k in D.KS:
        s = D.stat_members(SS[k])
        for W in D.WS:
            X = np.array([n_[(nm, k, W)] for n_ in NUL], "f8"); mu = np.nanmean(X, axis=0); sd = np.nanstd(X, axis=0, ddof=1); z = (s[W] - mu) / sd; ok = np.isfinite(z) & (sd > 0); z = z[ok]
            q2 = np.sort(np.where(np.isfinite(X), X, -np.inf), axis=0)[-2][ok]; err = z.std() / np.sqrt(len(z)); above = np.mean(s[W][ok] > q2)
            good = abs(z.mean()) < 0.1 and np.mean(z > 3) <= 0.005 if nm == "set" else True; verdict &= bool(good)
            out("   k=%2d W=%.1f d: sets %4d | mean z %+.3f +- %.3f | sd of z %.3f | z > 3: %.2f%% | z < -3: %.2f%% | above the null's 2nd-largest: %.2f%% | raw S: sets %+.3f, null %+.3f%s"
                % (k, W, len(z), z.mean(), err, z.std(), 100 * np.mean(z > 3), 100 * np.mean(z < -3), 100 * above, np.nanmean(s[W][ok]), np.nanmean(mu[ok]), "" if nm == "ctrl" else (" -> ok" if good else " -> FAILS")))
out("8.2:", "PASS" if verdict else "FAIL")
open(os.path.join(RUN, "PRESEAL_8_2_SCRAMBLED_%d.txt" % SEED), "w").write("\n".join(L) + "\n")
