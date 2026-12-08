#!/usr/bin/env python3
"""D20 result report (after mode real or fakereal). Usage: d20_report.py <run_dir> <label>.
Family p-values, background gate G3, groups above the family thresholds with the candidate checks of the registration,
and the three highest groups of every K key (a description, whatever their value)."""
import os, sys, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import d20_balance as B
RUN, LABEL = os.path.expanduser(sys.argv[1]), sys.argv[2]
PAR = json.load(open(os.path.join(RUN, "params.json"))); Z = np.load(os.path.join(PAR["d18_prep"], "prep.npz")); Q = np.load(os.path.join(RUN, "d20prep.npz"))
R = np.load(os.path.join(RUN, "real.npz")); GM = np.load(os.path.join(RUN, "maxt_groupmax.npz"))
mx = json.load(open(os.path.join(RUN, "maxt.json"))); rj = json.load(open(os.path.join(RUN, "real.json")))
bad = set(json.load(open(os.path.join(RUN, "NOT_CALIBRATED.json"))))
KS = (16, 32, 64); SN = {1: "N1", 2: "N2", 3: "C"}; L = []
def out(*a):
    L.append(" ".join(str(x) for x in a)); print(L[-1], flush=True)
cal, fs_null, thr, zthr = B.thresholds(mx["per_stat"]); fam = {f: np.sort(v) for f, v in fs_null.items()}
real_b = B.fam_stats([rj["per_stat"]], cal)
out("D20 RESULT", LABEL, "(STAND-IN: a null realisation, not the catalogue)" if rj.get("fake") else "", "| sample stars", len(Z["sid"]), "| scored stars", int(Q["valid"].sum()))
out("balanced thresholds (family-wise 1%):", {f: (round(v, 3) if v is not None else None) for f, v in thr.items()})
out("balanced real family statistics:", {f: round(float(v[0]), 3) for f, v in real_b.items()}, "| family p:",
    {f: round((1 + int((fam[f] >= real_b[f][0]).sum())) / (len(fam[f]) + 1.0), 4) for f in B.FAMS if thr[f] is not None})
out("real maxima per key (z):", {k: round(v, 2) for k, v in sorted(rj["per_stat"].items())})
out("per-key z thresholds:", {k: round(v, 2) for k, v in sorted(zthr.items())})
VALID = Q["valid"]; W0 = np.where(VALID, Q["w"], 0.0); Q0 = np.where(VALID, Q["q"], 0.0); idx = Z["idx"]; live = Z["live"]
out("\nG3 BACKGROUND GATE: fraction of groups whose real z exceeds the largest of their 1,000 null z (expected 0.0010)")
notinf = set()
for st in (1, 2, 3):
    for k in KS:
        rows = (Z["strat%d" % k] == st) & Q["el%d" % k]; z = R["z%d" % k][rows]; g = GM["g%d" % k][rows]; ok = np.isfinite(z) & np.isfinite(g)
        if ok.sum() < 100:
            continue
        fr = float(np.mean(z[ok] > g[ok])); exp = ok.sum() / 1001.0; flag = fr > 3 / 1001.0 and exp >= 30
        if flag:
            notinf.add("%d_g%d" % (st, k))
        out("   %s k=%2d groups %7d  beyond %6d (%.4f)  expected %.0f  %s%s" % (SN[st], k, ok.sum(), int((z[ok] > g[ok]).sum()), fr, exp,
            "NOT INFORMATIVE (> 3x)" if flag else "ok", "  [not calibrated]" if "%d_g%d" % (st, k) in bad else ""))


def describe(gi, k, st):
    mem = idx[gi, :k]; w = W0[mem]; q = R["q%d" % st][mem]; ctr = live[gi]
    G = lambda m: -(w[m] * q[m]).sum() / max(np.sqrt((w[m] ** 2).sum()), 1e-30)
    rng = np.random.default_rng([20, 5, int(gi), k]); h = rng.permutation(k) < k // 2
    top = np.argsort(-w)[:2]; rest = np.ones(k, bool); rest[top] = False
    sig = float(Z["sig%d" % k][gi]); fcl = float(Z["fcl%d" % k][gi])
    c1 = sig >= 5.0 and st != 3; c2 = G(h) > 1.0 and G(~h) > 1.0; c3 = G(rest) >= 3.0
    out("      group centre source_id %d | z %.2f | G %.2f | distance %.0f ly | l %.1f b %.1f | radius %.0f ly | effective members %.1f | scored members %d of %d" % (
        Z["sid"][ctr], R["z%d" % k][gi], R["x%d" % k][gi], Z["d"][ctr], Z["l"][ctr], Z["b"][ctr], Z["r%d" % k][gi], Q["neff%d" % k][gi], int(VALID[mem].sum()), k))
    out("      checks: (1) tangential dispersion %.1f km/s, cluster fraction %.2f: %s | (2) halves G %.2f / %.2f: %s | (3) G without the two heaviest members %.2f: %s" % (
        sig, fcl, "ok" if c1 else "FAILS", G(h), G(~h), "ok" if c2 else "FAILS", G(rest), "ok" if c3 else "FAILS"))
    out("      members by contribution (source_id, G mag, BP-RP, period d, c, error, cell median c, q, w):")
    for j in np.argsort(w * q)[:min(k, 16)]:
        s = mem[j]
        out("        %d  %.2f  %.2f  %6.2f  %7.3f  %.3f  %.3f  %6.2f  %.2f" % (Z["sid"][s], Z["g"][s], Z["bprp"][s], Z["P"][s], Q["c"][s], Q["ec"][s], Q["cm"][s], q[j], w[j]))
    return c1 and c2 and c3


out("\nGROUPS ABOVE THE FAMILY THRESHOLD (grey side; N1 = candidate stratum, N2 and C = leads; other side H = leads)")
nfound = 0
for st in (1, 2, 3):
    for side in "gh":
        for k in KS:
            key = "%d_%s%d" % (st, side, k)
            if key not in zthr:
                continue
            rows = np.where((Z["strat%d" % k] == st) & Q["el%d" % k])[0]; z = R["z%d" % k][rows] * (1 if side == "g" else -1)
            hit = rows[np.isfinite(z) & (z > zthr[key])]
            if not len(hit):
                continue
            if key in bad or (side == "g" and key in notinf):
                out("   %s %s k=%d: %d groups above threshold, NOT EXAMINED (%s)" % (SN[st], side, k, len(hit), "not calibrated" if key in bad else "failed G3")); continue
            hit = hit[np.argsort(-(R["z%d" % k][hit] * (1 if side == "g" else -1)))]
            out("   %s %s k=%d: %d groups above threshold z %.2f" % (SN[st], side, k, len(hit), zthr[key]))
            used = np.zeros(len(Z["sid"]), bool)
            for gi in hit[:400]:
                mem = idx[gi, :k]
                if used[mem].mean() > 0.5:
                    continue
                used[mem] = True; nfound += 1
                okc = describe(gi, k, st)
                out("      -> %s" % ("CANDIDATE (all checks passed; a candidate is not a detection)" if (st == 1 and side == "g" and okc) else "LEAD"))
if not nfound:
    out("   none")
out("\nHIGHEST THREE GROUPS OF EACH GREY-SIDE KEY (description only)")
for st in (1, 2):
    for k in KS:
        rows = np.where((Z["strat%d" % k] == st) & Q["el%d" % k])[0]
        if not len(rows):
            continue
        z = R["z%d" % k][rows]; used = np.zeros(len(Z["sid"]), bool); n = 0
        out("   %s k=%d (threshold z %s)" % (SN[st], k, round(zthr.get("%d_g%d" % (st, k), np.nan), 2)))
        for gi in rows[np.argsort(-np.nan_to_num(z, nan=-np.inf))][:200]:
            mem = idx[gi, :k]
            if used[mem].mean() > 0.5:
                continue
            used[mem] = True; n += 1; describe(gi, k, st)
            if n == 3:
                break
open(os.path.join(RUN, "D20_RESULT_%s.txt" % LABEL), "w").write("\n".join(L) + "\n")
