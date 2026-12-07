#!/usr/bin/env python3
"""D18 result report (after mode real). Usage: d18_report.py <prep_dir> <run_dir> <label>. Aggregate counts first (G3),
then groups above the family thresholds, the catalogue-wide numbers and the positive control G4."""
import os, sys, json
import numpy as np
PREP, RUN, LABEL = os.path.expanduser(sys.argv[1]), os.path.expanduser(sys.argv[2]), sys.argv[3]
Z = np.load(os.path.join(PREP, "prep.npz")); R = np.load(os.path.join(RUN, "real.npz")); GM = np.load(os.path.join(RUN, "maxt_groupmax.npz"))
mx = json.load(open(os.path.join(RUN, "maxt.json"))); rj = json.load(open(os.path.join(RUN, "real.json")))
bad = set(json.load(open(os.path.join(RUN, "NOT_CALIBRATED.json"))))
PAR = json.load(open(os.path.join(PREP, "params.json")))
KS = (16, 32, 64); SN = {1: "N1", 2: "N2", 3: "C"}
L = []
def out(*a):
    L.append(" ".join(str(x) for x in a)); print(L[-1], flush=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import d18_balance as B
cal, fs_null, thr, zthr = B.thresholds(mx["per_stat"])
fam = {f: np.sort(v) for f, v in fs_null.items()}
def pval(key, z):
    f = B.family_of(key); med, sc = cal[key]
    return (1 + int((fam[f] >= (z - med) / sc).sum())) / (len(fam[f]) + 1.0)
real_b = B.fam_stats([rj["per_stat"]], cal)
out("balanced real family statistics:", {f: round(float(v[0]), 3) for f, v in real_b.items()}, "| family p:",
    {f: round((1 + int((fam[f] >= real_b[f][0]).sum())) / (len(fam[f]) + 1.0), 4) for f in B.FAMS if thr[f] is not None})
out("D18 RESULT", LABEL, "| sample stars", len(Z["sid"]), "| balanced thresholds (family-wise 1%):", thr)
out("real family maxima:", rj["families"])
out("\nG3 BACKGROUND GATE: fraction of groups whose real z exceeds the largest of their 1,000 null z (expected 0.0010)")
notinf = set()
for st in (1, 2, 3):
    for s in ("a", "b", "c", "la", "lb", "t2"):
        if st == 3 and s not in ("b", "c"):
            continue
        for k in KS:
            rows = Z["strat%d" % k] == st
            z = R["z_%s%d" % (s, k)][rows]; g = GM["%s%d" % (s, k)][rows]
            ok = np.isfinite(z) & np.isfinite(g)
            if ok.sum() < 100:
                continue
            fr = float(np.mean(z[ok] > g[ok])); exp = ok.sum() / 1001.0
            flag = fr > 3 / 1001.0 and exp >= 30
            if flag:
                notinf.add("%d_%s%d" % (st, s, k))
            out("   %s %-3s k=%2d groups %7d  beyond %6d (%.4f)  expected %.0f  %s%s" % (SN[st], s, k, ok.sum(), int((z[ok] > g[ok]).sum()), fr, exp,
                "NOT INFORMATIVE (> 3x)" if flag else "ok", "  [not calibrated]" if "%d_%s%d" % (st, s, k) in bad else ""))
out("\nGROUPS ABOVE THE FAMILY THRESHOLD")
live = Z["live"]; idx = Z["idx"]; nfound = 0
for st, famP, famT in ((1, "P1", "T21"), (2, "P2", "T22"), (3, "C", None)):
    for s in ("a", "b", "c", "la", "lb", "t2"):
        f = famT if s == "t2" else famP
        if f is None or thr.get(f) is None or (st == 3 and s not in ("b", "c")):
            continue
        for k in KS:
            key = "%d_%s%d" % (st, s, k)
            rows = np.where(Z["strat%d" % k] == st)[0]
            z = R["z_%s%d" % (s, k)][rows]
            if key not in zthr:
                continue
            hit = rows[np.isfinite(z) & (z > zthr[key])]
            if not len(hit):
                continue
            if key in notinf:
                out("   %s %s k=%d: %d groups above threshold, NOT EXAMINED (failed G3)" % (SN[st], s, k, len(hit))); continue
            hit = hit[np.argsort(-R["z_%s%d" % (s, k)][hit])]
            out("   %s %s k=%d: %d groups above threshold z %.2f%s" % (SN[st], s, k, len(hit), zthr[key], " [statistic not calibrated]" if key in bad else ""))
            used = np.zeros(len(Z["sid"]), bool)
            for gi in hit[:400]:
                mem = idx[gi, :k]
                if used[mem].mean() > 0.5:
                    continue
                used[mem] = True; nfound += 1
                c = mem[0]; zz = float(R["z_%s%d" % (s, k)][gi])
                out("      centre %d l=%.2f b=%.2f d=%.0f ly r=%.1f ly | z=%.2f x=%.3f p_family=%.4f bits=%.1f | v_disp %.1f km/s, in clusters %.0f%%, spike members %d, ecl bands %s, readable upper bound %.0f bits" % (
                    Z["sid"][c], Z["l"][c], Z["b"][c], Z["d"][c], Z["r%d" % k][gi], zz, float(R["x_%s%d" % (s, k)][gi]), pval(key, zz), -np.log2(pval(key, zz)),
                    Z["sig%d" % k][gi], 100 * Z["fcl%d" % k][gi], int(Z["spike"][mem].sum()), np.bincount(Z["band"][mem], minlength=6).tolist(),
                    PAR["channel"] * PAR.get("b_star", 4.87) * k))
if not nfound:
    out("   none")
out("\nCATALOGUE-WIDE NUMBERS (z against the 200 standardising realisations; they enter the family-P maxima)")
out("   T1f repeat:", {k: round(v, 2) for k, v in rj["t1f"].items()})
out("   " + ", ".join("%s z=%.2f (value %.3f)" % (n, z, v) for n, z, v in zip(rj["cat_names"], rj["zc"], rj["cat"])))
for key in sorted(rj["per_stat"]):
    nm = key.split("_", 1)[1]
    if nm[0] in "fjn" and key in zthr:
        zz = rj["per_stat"][key]
        out("   %-9s z %.2f  threshold %.2f  %s" % (key, zz, zthr[key], "ABOVE" if zz > zthr[key] else "below"))
out("\nG4 POSITIVE CONTROL: unison of residuals to the group's own period-colour sequence, cluster patches")
cl = Z["cl_name"]
for name, lab in (("Melotte_25", "Hyades"), ("NGC_2632", "Praesepe"), ("Melotte_22", "Pleiades")):
    for k in KS:
        rows = np.where((Z["strat%d" % k] == 3) & (cl[idx[:, 0]] == name))[0]
        if not len(rows):
            out("   %s k=%d: no patch in the sample" % (lab, k)); continue
        za = R["z_a%d" % k][rows]; zb = R["z_b%d" % k][rows]; zc = R["z_c%d" % k][rows]
        ta = zthr.get("2_a%d" % k, np.inf); tb = zthr.get("3_b%d" % k, np.inf); tc = zthr.get("3_c%d" % k, np.inf)
        out("   %s k=%d: patches %d | unison z median %.2f max %.2f | above the N2 unison threshold (%.2f): %d | comb above the C thresholds: %d" % (
            lab, k, len(rows), np.nanmedian(za), np.nanmax(za), ta, int((za > ta).sum()), int(((zb > tb) | (zc > tc)).sum())))
open(os.path.join(RUN, "D18_RESULT_%s.txt" % LABEL), "w").write("\n".join(L) + "\n")
