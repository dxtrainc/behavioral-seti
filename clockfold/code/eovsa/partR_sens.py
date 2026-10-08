#!/usr/bin/env python3
"""Correction to the EOVSA scale-up Part R sensitivity: the registered run added its test signals AFTER the per-segment
quadratic detrend. Here the SAME statistic (per-series decoy ratios, Gamma sum per band set) and the SAME registered
threshold (1.1e-6) are used, with the same random-sign-per-baseline square-wave delay, but injected into the RAW 60-s
delays BEFORE the per-segment quadratic. Clocks: the six registered Part R clocks (Amendment 4), bits nearest 5.1 h and
1.5 h. Usage: partR_sens.py REDDIR"""
import os, sys, math, numpy as np
from multiprocessing import Pool
from scipy.stats import gamma as gdist
RD = sys.argv[1]
sys.argv = ["wobble.py", RD, "C", "16"]; sys.path.insert(0, os.path.expanduser("~/eovsa"))
exec(open(os.path.expanduser("~/eovsa/wobble.py")).read().split('if __name__ == "__main__":')[0])
sys.argv = ["eovsa_scale.py", RD, os.path.expanduser("~/radio/red"), "R"]; import eovsa_scale as E
THR = 1.1e-6; BSETS = E.BSETS
D = load(); T = D["T"]; B = E.RATE; L0 = L0_deg(T); frac = (-L0 / 360) % 1; phic = frac + np.round(T / 27.2753 - frac)
BASE = {"carr": phic, "eq": phic + (E.W_EQ - E.W_CARR) * T / 360.0, "core": phic + (E.W_CORE - E.W_CARR) * T / 360.0,
        "carrS": T * E.RATE["carrS"], "eqS": T * E.RATE["eqS"], "coreS": T * E.RATE["coreS"]}
sgn = dict(zip(sorted(set(D["BL"])), np.random.default_rng(29).choice([-1, 1], len(set(D["BL"])))))
SG = np.array([sgn[b] for b in D["BL"]])[D["SID"]]; NSER = len(D["BAND"])
def job(args):
    c, k, A, tr = args
    ph00 = np.random.default_rng(200 + tr).uniform(0, 1); inj = A * SG * np.sign(np.sin(2 * np.pi * (k * BASE[c] + ph00)))
    Y = detrend_quad(T, D["R"] + inj, D["SEG"]); r = np.full(NSER, np.nan)
    for s in range(NSER):
        m = D["SID"] == s; r[s] = E.r_series((Y[m], BASE[c][m], np.array([k]), np.array([1.0])))[0, 0]
    out = {}
    for bset, n in BSETS:
        sel = np.isin(D["BAND"], bset) & np.isfinite(r); out[n] = gdist.sf(np.sum(r[sel]), max(sel.sum(), 1)) < THR
    return (c, k, A), out
if __name__ == "__main__":
    jobs = []
    for c in E.RATE:
        ks = E.ks_for(c)
        for P_h in (5.1, 1.5):
            k = int(ks[np.argmin(np.abs(24 / (ks * E.RATE[c]) - P_h))])
            jobs += [(c, k, A, tr) for A in (0.1, 0.3, 1.0, 3.0, 10.0) for tr in range(3)]
    with Pool(16) as pool: res = pool.map(job, jobs)
    agg = {}
    for key, out in res:
        a = agg.setdefault(key, {n: 0 for _, n in BSETS})
        for n, h in out.items(): a[n] += h
    print(f"series {NSER}; threshold {THR} (registered Part R); injection BEFORE the per-segment quadratic")
    for (c, k, A), a in sorted(agg.items(), key=lambda x: (x[0][0], -24 / (x[0][1] * E.RATE[x[0][0]]), x[0][2])):
        print(f"  {c:6s} k={k:4d} ({24/(k*E.RATE[c]):.1f} h) {A:5.1f} ps: " + ", ".join(f"{n}:{h}/3" for n, h in a.items()), flush=True)
