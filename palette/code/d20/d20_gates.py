#!/usr/bin/env python3
"""D20 gates G1 and G2 from the dry realisations (the tests of d18_gates.py). Usage: d20_gates.py <run_dir>.
Writes GATES.txt; GATES_OK only if families K1 and K2 both have groups and pass G2. A key failing G1 or its own G2 is listed in
NOT_CALIBRATED.json and cannot yield a candidate or a lead."""
import os, sys, json
import numpy as np
from scipy.stats import kstest
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import d20_balance as B
RUN = os.path.expanduser(sys.argv[1])
mx = json.load(open(os.path.join(RUN, "maxt.json"))); dr = json.load(open(os.path.join(RUN, "dry.json")))
L = []; bad = []; fam_ok = True
def out(*a):
    L.append(" ".join(str(x) for x in a)); print(L[-1], flush=True)
out("D20 GATES  max-T realisations:", mx["n"], " dry realisations:", len(dr["per_stat"]))
out("G1 (dry realisation 1: fraction of groups beyond their own 1% null level; pass 0.5%-2%)")
for key, (n, frac) in sorted(dr["g1"].items()):
    ok = 0.005 <= frac <= 0.02
    if not ok:
        bad.append(key)
    out("   %-8s groups %7d  fraction %.4f  %s" % (key, n, frac, "pass" if ok else "FAIL"))
cal, fs_null, thr, zthr = B.thresholds(mx["per_stat"]); fs_dry = B.fam_stats(dr["per_stat"], cal)
def g2(null, dry):
    null = np.sort(np.array(null, float)); dry = np.array(dry, float)
    if np.isfinite(null).sum() < 0.9 * len(null) or not np.isfinite(dry).all():
        return None
    ranks = (np.searchsorted(null, dry) + 0.5) / (len(null) + 1.0)
    t = null[-max(1, len(null) // 100)]
    return kstest(ranks, "uniform").pvalue, int((dry > t).sum()), float(t)
out("G2 (ranks of dry family statistics among the max-T ones: KS p > 0.01 and at most 3 of 50 above threshold)")
for f in B.FAMS:
    r = g2(fs_null[f], fs_dry[f])
    if r is None:
        out("   family %-4s no groups (skipped)" % f)
        if f in ("K1", "K2"):
            fam_ok = False
        continue
    ok = r[0] > 0.01 and r[1] <= 3
    if f in ("K1", "K2"):
        fam_ok &= ok
    out("   family %-4s KS p %.3f  above threshold %d  balanced threshold %.3f  %s" % (f, r[0], r[1], r[2], "pass" if ok else "FAIL"))
out("   per-key z thresholds:", {k: round(v, 2) for k, v in sorted(zthr.items())})
for k in sorted(k for k in mx["per_stat"][0] if k != "r"):
    r = g2([d.get(k, np.nan) for d in mx["per_stat"]], [d.get(k, np.nan) for d in dr["per_stat"]])
    if r is None:
        continue
    ok = r[0] > 0.01 and r[1] <= 3
    if not ok:
        bad.append(k)
    out("   stat %-8s KS p %.3f  above own 1%% level %d  %s" % (k, r[0], r[1], "pass" if ok else "FAIL"))
kbad = sorted(set(b for b in bad if B.family_of(b) in ("K1", "K2")))
json.dump(sorted(set(bad)), open(os.path.join(RUN, "NOT_CALIBRATED.json"), "w"))
out("NOT CALIBRATED statistics:", sorted(set(bad)) or "none", "| among the K keys:", kbad or "none")
out("GATES:", "PASS" if fam_ok else "FAIL")
open(os.path.join(RUN, "GATES.txt"), "w").write("\n".join(L) + "\n")
if fam_ok:
    open(os.path.join(RUN, "GATES_OK"), "w").write("ok\n")
