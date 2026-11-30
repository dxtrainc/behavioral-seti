#!/usr/bin/env python3
"""D8 decision rules (D8_PREREG.txt DECISION / DRY RUN gate) over the merged fold parts.
Counted families: F1 (lines), F2 (groups, contrasts), F3 (alpha pairs, alpha estimator); velocity and depth; rotation clocks
(after day notch + wrong-clock line masks) and p-mode k = 2..22 (k = 1 reported only). Bonferroni at 0.01 over all counted
tests; leave-one-out over the 40 wrong clocks (> 1 firing -> threshold below the second-lowest minimum); MASKED_CANDIDATE
1e3 rule; CONTROL groups and PERMUTATION groups reported against the same threshold (the permutation calibration of the
gate: fraction of random groups with a counted test below the threshold, target <= 2.5%).
Usage: d8_decide.py RUNDIR [TOPN]"""
import sys, glob, pickle, numpy as np
RD = sys.argv[1]; TOP = int(sys.argv[2]) if len(sys.argv) > 2 else 12
R = {}
for f in sorted(glob.glob(f"{RD}/part*.pkl")): R.update(pickle.load(open(f, "rb")))
CL = ["carr", "eq", "core", "carrS", "eqS", "coreS"]
fam = lambda k: "F1" if k.startswith("F1") else "F2" if k.startswith("F2") else "F3" if k.startswith("F3") else "CT" if k.startswith("CT") else "PM"
def tests(r):
    out = []
    for ci, ks, ps, fr in r["true"]: out += [(CL[ci], int(k), float(p), float(f)) for k, p, f in zip(ks, ps, fr)]
    if r["pm"]:
        for k, p in r["pm"][0].items():
            if k >= 2: out.append(("pmode", int(k), float(p), 0.0))
    return out
def pm_wmin(r):
    if not r["pm"]: return np.ones(40)
    return np.array([min([p for k, p in d.items() if k >= 2] + [1.0]) for d in r["pm"][1:]])
missing = [k for k, v in R.items() if v is None]
cnt = {k: v for k, v in R.items() if v is not None and fam(k[0]) in ("F1", "F2", "F3")}
P = []; meta = []
for it, r in cnt.items():
    for c, k, p, f in tests(r): P.append(p); meta.append((it, c, k, f))
P = np.array(P); thr = 0.01 / len(P)
print(f"items {len(R)} (None/too short {len(missing)}); counted items {len(cnt)}; counted tests {len(P)}; Bonferroni p < {thr:.2e}")
print(f"null check p<0.01 {100*np.mean(P<0.01):.2f}%  p<1e-3 {100*np.mean(P<1e-3):.3f}%")
for F in ("F1", "F2", "F3"):
    pf = np.array([P[i] for i, m in enumerate(meta) if fam(m[0][0]) == F])
    if len(pf): print(f"   {F}: {len(pf)} tests, p<0.01 {100*np.mean(pf<0.01):.2f}%  p<1e-3 {100*np.mean(pf<1e-3):.3f}%  min {pf.min():.1e}")
W = np.min(np.array([np.minimum(v["wmin"], pm_wmin(v)) for v in cnt.values()]), 0); ws = np.sort(W); fires = int(np.sum(W < thr))
print(f"leave-one-out: {fires}/40 wrong clocks fire; lowest {', '.join(f'{x:.1e}' for x in ws[:3])}")
thr_use = min(thr, ws[1]) if fires > 1 else thr
if fires > 1: print(f"  -> EMPIRICAL threshold {thr_use:.2e} (registered rule)")
o = np.argsort(P)[:TOP]
print("leading counted tests:")
for i in o:
    it, c, k, f = meta[i]; print(f"  {P[i]:.2e}  {it[0]:7s} {str(it[1])[:34]:34s} {c:6s} k={k:5d}  {('%.2f h' % (24/f)) if f else 'p-mode'}  {'PASSES' if P[i] < thr_use else ''}")
nm, flagged = 0, []
for it, r in cnt.items():
    for ci, k, p, f, lmin in r["masked"]:
        if p < thr_use: nm += 1; flagged += [(p, it, CL[ci], k, lmin)] if p <= 1e-3 * lmin else []
print(f"MASKED (Test 26): {nm} true tests below the threshold removed by line masks; masked candidates: {len(flagged)}")
for F, lab in (("CT", "CONTROL groups (orders, depth deciles)"), ("PM", "PERMUTATION groups")):
    its = {k: v for k, v in R.items() if v is not None and fam(k[0]) == F}
    mins = np.array([min(t[2] for t in tests(v)) for v in its.values()])
    print(f"{lab}: {len(its)} series; with a counted-style test below the threshold: {int(np.sum(mins < thr_use))} ({100*np.mean(mins < thr_use):.2f}%); "
          f"p<0.01 fraction {100*np.mean(np.concatenate([[t[2] for t in tests(v)] for v in its.values()]) < 0.01):.2f}%")
passing = int(np.sum(P < thr_use)); print(f"final threshold {thr_use:.2e}; counted tests passing: {passing}")
