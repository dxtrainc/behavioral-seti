#!/usr/bin/env python3
"""D19 gates G1 and G2 from the dry realisations. Usage: d19_gates.py <run_dir>. Writes GATES.txt; GATES_OK if every
family that has groups passes G2. Statistics failing G1 or their own G2 are listed in NOT_CALIBRATED.json."""
import os, sys, json
import numpy as np
from scipy.stats import kstest
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
RUN = os.path.expanduser(sys.argv[1])
mx = json.load(open(os.path.join(RUN, "maxt.json"))); dr = json.load(open(os.path.join(RUN, "dry.json")))
L = []; bad = []; fam_ok = True
def out(*a):
    L.append(" ".join(str(x) for x in a)); print(L[-1], flush=True)
out("D19 GATES  max-T realisations:", mx["n"], " dry realisations:", len(dr["families"]))
out("G1 (dry realisation 1: fraction of groups beyond their own 1% null level; pass 0.5%-2%)")
for key, (n, frac) in sorted(dr["g1"].items()):
    ok = 0.005 <= frac <= 0.02
    if not ok:
        bad.append(key)
    out("   %-8s groups %7d  fraction %.4f  %s" % (key, n, frac, "pass" if ok else "FAIL"))
import d19_balance as B
cal, fs_null, thr, zthr = B.thresholds(mx["per_stat"])
fs_dry = B.fam_stats(dr["per_stat"], cal)
def g2(null, dry):
    null = np.sort(np.array(null)); dry = np.array(dry)
    fin = np.isfinite(null)
    if fin.sum() < 0.9 * len(null) or not np.isfinite(dry).all():
        return None
    ranks = (np.searchsorted(null, dry) + 0.5) / (len(null) + 1.0)
    p = kstest(ranks, "uniform").pvalue
    t = null[-max(1, len(null) // 100)]
    return p, int((dry > t).sum()), float(t)
out("G2 (ranks of dry family statistics among the max-T ones: KS p > 0.01 and at most 3 of 50 above threshold)")
for f in B.FAMS:
    r = g2(fs_null[f], fs_dry[f])
    if r is None:
        out("   family %-4s no groups (skipped)" % f); continue
    ok = r[0] > 0.01 and r[1] <= 3
    fam_ok &= ok
    out("   family %-4s KS p %.3f  above threshold %d  balanced threshold %.3f  %s" % (f, r[0], r[1], r[2], "pass" if ok else "FAIL"))
out("   per-key z thresholds:", {k: round(v, 2) for k, v in sorted(zthr.items())})
keys = sorted(k for k in mx["per_stat"][0] if k != "r")
for k in keys:
    r = g2([d.get(k, np.nan) for d in mx["per_stat"]], [d.get(k, np.nan) for d in dr["per_stat"]])
    if r is None:
        continue
    ok = r[0] > 0.01 and r[1] <= 3
    if not ok:
        bad.append(k)
    out("   stat %-10s KS p %.3f  above own 1%% level %d  %s" % (k, r[0], r[1], "pass" if ok else "FAIL"))
json.dump(sorted(set(bad)), open(os.path.join(RUN, "NOT_CALIBRATED.json"), "w"))
out("NOT CALIBRATED statistics (cannot yield a candidate):", sorted(set(bad)) or "none")
out("FAMILIES:", "PASS" if fam_ok else "FAIL")
open(os.path.join(RUN, "GATES.txt"), "w").write("\n".join(L) + "\n")
if fam_ok:
    open(os.path.join(RUN, "GATES_OK"), "w").write("ok\n")
