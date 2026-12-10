#!/usr/bin/env python3
"""D21 part A: the two fixed target lists. Reads geometry and Gaia (D20) values only; no TESS value is read.
Target B: union of the members of the four D20 pass-K groups (scan-matched stratum) named in the registration.
Target C: union of the members of the three D20 pass-KB groups (stratum C; pass KB uses the D18 pass-B geometry).
Writes targets.npz (sid, target code 1 = B, 2 = C) and TARGETS.txt. Usage: d21_targets.py <out_dir>"""
import os, sys, numpy as np
H = os.path.expanduser; OUT = H(sys.argv[1]); L = []
def out(*a):
    L.append(" ".join(str(x) for x in a)); print(L[-1], flush=True)
SPEC = {"B": ("~/d20/geom/K/prep.npz", "~/d20/runs/K/d20prep.npz", 2, {32: [4977721621229902464], 64: [4973625047062936832, 6523548761299585920, 6524785437003957120]}),
        "C": ("~/d18/prep/B/prep.npz", "~/d20/runs/KB/d20prep.npz", 3, {32: [3320761858777740928], 64: [3222620516033755264, 3216669095815044096]})}
sids = []; code = []
for t, (prep, dq, strat, cen) in SPEC.items():
    Z = np.load(H(prep), allow_pickle=True); Q = np.load(H(dq)); un = set(); csid = Z["sid"][Z["live"]]
    for k, cs in cen.items():
        for c in cs:
            gi = np.where(csid == c)[0]
            assert len(gi) == 1 and Z["strat%d" % k][gi[0]] == strat, (t, k, c)
            un |= set(Z["idx"][gi[0], :k].tolist())
    un = np.array(sorted(un)); v = Q["valid"][un]
    dc = float(np.median(Q["c"][un][v]) - np.median(Q["cm"][un][v]))
    out("target %s: %d stars | with a D20 scored value %d | median chromatic index %.3f | median of their cells' medians %.3f | difference dc %+.3f" % (
        t, len(un), int(v.sum()), np.median(Q["c"][un][v]), np.median(Q["cm"][un][v]), dc))
    out("   median distance %.0f ly | l %.1f b %.1f | median G %.2f | median BP-RP %.2f" % (np.median(Z["d"][un]), np.median(Z["l"][un]), np.median(Z["b"][un]), np.median(Z["g"][un]), np.median(Z["bprp"][un])))
    sids.append(Z["sid"][un]); code.append(np.full(len(un), 1 if t == "B" else 2)); SPEC[t] = dc
s = np.concatenate(sids); c = np.concatenate(code); assert len(np.unique(s)) == len(s), "a star is in both targets"
np.savez(os.path.join(OUT, "targets.npz"), sid=s, target=c, dc_B=SPEC["B"], dc_C=SPEC["C"])
out("source identifiers, target B:"); out(" ".join(str(x) for x in s[c == 1]))
out("source identifiers, target C:"); out(" ".join(str(x) for x in s[c == 2]))
open(os.path.join(OUT, "TARGETS.txt"), "w").write("\n".join(L) + "\n")
