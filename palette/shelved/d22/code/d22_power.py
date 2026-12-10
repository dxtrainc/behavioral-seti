#!/usr/bin/env python3
"""D22 pre-seal check 8.3: power on a NULL background. The background is one donor draw (every star replaced by a control
star with its own transits; default_rng([22, 3, 900 + draw])), so no real group's values are scored. For 20 random N1
groups free of catalogued-cluster members, a common signal is added to the G magnitudes of m of the k members at their
true transit times, the member is re-standardised and scored exactly as data:
  (a) sinusoid, one period per group (log-uniform 2 to 50 d), all members in phase; semi-amplitude = A x the star's scatter;
  (b) slow irregular curve (random walk on a 0.5 d grid, smoothed over 5 d), same rms as (a).
A = 0.3, 0.5, 1.0; m = 4, 6, 8, 12, 16, 24. A draw is recovered if at least 10 of its 20 groups exceed the balanced
threshold of the key; m is recovered if 4 of 5 draws are; DEPTH = the smallest m from which every larger m is recovered.
Usage: d22_power.py <run_dir> <nproc>"""
import os, sys, json, numpy as np
RUN, NP_ = sys.argv[1], int(sys.argv[2])
sys.argv = ["d22_run.py", "power", RUN]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import d22_run as D, d22_balance as BAL, d22_lib as B
from multiprocessing import Pool
RUN = os.path.expanduser(RUN); Z = D.Z; NS = D.NS; L = []
def out(*a):
    L.append(" ".join(str(x) for x in a)); print(L[-1], flush=True)
S = dict(np.load(os.path.join(RUN, "std.npz"))); mx = json.load(open(os.path.join(RUN, "maxt.json")))
cal, fs, thr, zthr = BAL.thresholds(mx["per_stat"], D.KEYS)
MS = (4, 6, 8, 12, 16, 24); AMPS = (0.3, 0.5, 1.0); PATS = ("sinusoid", "slow irregular"); NDRAW = 5; NGRP = 20
MAG, SC, PTR, T = D.E["mag"], D.E["sc"], D.PTR, D.T; IDX = D.IDX; CLEAN = {k: np.where(Z["fcl%d" % k][D.ROWS[k]] == 0)[0] for k in D.KS}   # arrays read before the workers fork
GRID = np.arange(D.T0, D.T0 + D.SPAN + 1, 0.5)


def series(s, sig=None):
    a, b = PTR[s], PTR[s + 1]
    if sig is None:
        return T[a:b], D.Y[a:b]
    x, _, _ = B.standardise(MAG[a:b] + sig); return T[a:b], x - D.CMED[a:b]


def shape(pat, rng):
    if pat == "sinusoid":
        P = np.exp(rng.uniform(np.log(2), np.log(50))); ph = rng.uniform(0, 2 * np.pi); return lambda t: np.sin(2 * np.pi * t / P + ph)
    w = np.convolve(np.cumsum(rng.standard_normal(len(GRID))), np.ones(10) / 10, mode="same"); w -= w.mean(); w /= w.std() * np.sqrt(2)
    return lambda t: np.interp(t, GRID, w)


def task(a):
    k, pat, amp, m, draw = a; rng = np.random.default_rng([22, 4, k, PATS.index(pat), int(amp * 10), m, draw])
    don = D.draw(np.random.default_rng([22, 3, 900 + draw])); rows_all = CLEAN[k]
    pick = rng.choice(rows_all, NGRP, replace=False); zz = {W: [] for W in D.WS}; chk = 0.0
    for gi in pick:
        mem = np.unique(don[IDX[D.ROWS[k][gi], :k]]); mem = mem[mem < NS]; g = shape(pat, rng); inj = set(rng.choice(mem, min(m, len(mem)), replace=False).tolist())
        ser = [series(s, amp * SC[s] * g(T[PTR[s]:PTR[s + 1]]) if s in inj else None) for s in mem]; st = D.stat_series(ser)
        for W in D.WS:
            key = "k%d_w%g" % (k, W); zz[W].append((st[W] - S["mu_" + key][gi]) / S["sd_" + key][gi])
    return a, {W: [int(np.sum(np.array(zz[W]) > zthr["k%d_w%g" % (k, W)])), float(np.nanmedian(zz[W]))] for W in D.WS}


def selfcheck():
    """the direct statistic against the matrix statistic on a donor draw"""
    don = D.draw(np.random.default_rng([22, 3, 901])); worst = 0.0
    for k in D.KS:
        rows = D.ROWS[k][:5]; mem = don[IDX[rows, :k]]; a = D.stat_members(mem)
        for n in range(5):
            u = np.unique(mem[n]); u = u[u < NS]; b = D.stat_series([series(s) for s in u])
            worst = max(worst, max(abs(a[W][n] - b[W]) for W in D.WS))
    return worst


out("D22 PRE-SEAL CHECK 8.3: POWER ON A NULL BACKGROUND | run", os.path.basename(RUN.rstrip("/")), "| common mode", D.PAR.get("cm"), "| min references", D.PAR.get("nref"))
out("balanced z thresholds (family-wise 0.01 over six keys):", {k: round(v, 2) for k, v in zthr.items()}, "| null maxima median:", {k: round(cal[k][0], 2) for k in D.KEYS})
out("direct statistic against matrix statistic, 15 groups: largest difference %.2e" % selfcheck())
tasks = [(k, pat, amp, m, d) for k in D.KS for pat in PATS for amp in AMPS for m in MS if m <= k for d in range(NDRAW)]
with Pool(NP_) as p:
    RES = dict(p.map(task, tasks, chunksize=1))
DEPTH = {}
for k in D.KS:
    for pat in PATS:
        for amp in AMPS:
            ms = [m for m in MS if m <= k]; best = None; line = []
            for W in D.WS:
                rec = {m: sum(RES[(k, pat, amp, m, d)][W][0] >= NGRP // 2 for d in range(NDRAW)) for m in ms}; good = [rec[m] >= 4 for m in ms]; depth = None
                for i in range(len(ms)):
                    if all(good[i:]):
                        depth = ms[i]; break
                medz = {m: round(float(np.median([RES[(k, pat, amp, m, d)][W][1] for d in range(NDRAW)])), 1) for m in ms}
                line.append("W=%.1f d: recovered draws per m %s, median z %s -> depth %s" % (W, rec, medz, depth if depth else "not reached"))
                if depth and (best is None or depth < best):
                    best = depth
            DEPTH[(k, pat, amp)] = best
            out("k=%2d %-14s A=%.1f | " % (k, pat, amp) + " | ".join(line) + " | DEPTH m = %s" % (best if best else "not reached"))
out("\nRULE (k = 16, the better of the two patterns is not used: both are reported)")
for pat in PATS:
    d05, d10 = DEPTH[(16, pat, 0.5)], DEPTH[(16, pat, 1.0)]
    out("   %-14s: depth at A = 0.5: %s (weak test if worse than 8) | depth at A = 1.0: %s (shelve if worse than 12) -> %s" % (pat, d05 or "not reached", d10 or "not reached",
        "SHELVE" if (d10 is None or d10 > 12) else ("WEAK TEST" if (d05 is None or d05 > 8) else "meets both")))
open(os.path.join(RUN, "PRESEAL_8_3_POWER.txt"), "w").write("\n".join(L) + "\n")
