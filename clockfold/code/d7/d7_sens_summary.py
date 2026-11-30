#!/usr/bin/env python3
"""D7 SENSITIVITY summary: per segment / key / clock / amplitude, detections over the 5 phases under each part's registered
decision threshold (A rotation: empirical leave-one-out threshold 0, as 40/40 wrong clocks fired; B rotation: 3.03e-14, the lowest
wrong-clock LOO minimum (10/40 fired); B p-mode: Bonferroni 1.856e-12), a detection also needing the masked-candidate rules
(unmasked, or rule 2, or family). Also shown: detections against the Bonferroni 1.856e-12 alone, and the median p.
Usage: d7_sens_summary.py SENSDIR [BONFERRONI] [B_ROTATION_DECISION_THRESHOLD]  (D7b: 1.8977e-12 6.52e-13)"""
import sys, glob, json, numpy as np
from collections import defaultdict
D = sys.argv[1]; BONF = float(sys.argv[2]) if len(sys.argv) > 2 else 1.856e-12; THR = {("A", "carr"): 0.0, ("B", "carr"): float(sys.argv[3]) if len(sys.argv) > 3 else 3.03e-14, ("B", "pmode"): BONF}
G = defaultdict(list)
for f in sorted(glob.glob(f"{D}/[AB]_*.json")):
    r = json.load(open(f)); G[(r["segment"], r["key"], r["clock"], r["amp"])].append(r)
print(f"{len(G)} cells, {sum(len(v) for v in G.values())} runs")
print("seg  key    clock  amp      phases  median p   detected(decision)  detected(Bonferroni only)  masked")
for (seg, key, clk, amp), R in sorted(G.items()):
    thr = THR[(seg, clk)]; ok = lambda r, t: r["p"] < t and (not r["masked"] or r["rule2"] or r["fam_ok"])
    print(f"{seg:4s} {key:6d} {clk:6s} {amp:7.0e}  {len(R):5d}   {np.median([r['p'] for r in R]):9.2e}   {sum(ok(r, thr) for r in R)}/{len(R):<17d}  "
          f"{sum(ok(r, BONF) for r in R)}/{len(R):<24d} {sum(r['masked'] for r in R)}/{len(R)}")
