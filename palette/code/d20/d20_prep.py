#!/usr/bin/env python3
"""D20 preparation (one-star quantities and catalogue-wide cells only; no statistic of a spatial group's values).
Takes the D18 preparation of a pass unchanged (sample, groups, strata, control pools) and attaches to each star:
  cell   = (BP-RP bin of 0.2 mag) x (apparent G bin of 0.5 mag) x (tercile of the G scatter inside that bin)
  z      = (c - cell median c) / sqrt(error of c^2 + intrinsic variance of the cell)
  q      = normal score of the rank of z inside the cell (the SCORED VALUE)
  w      = max(cell median c, 0) / sqrt(error of c^2 + intrinsic variance)  (the expected shift of z if the star were grey)
Usage: d20_prep.py <params.json> <d18_prep_dir> <star_table.npz> <out_dir>"""
import os, sys, json, numpy as np
from scipy.stats import norm
PAR = json.load(open(sys.argv[1])); PREP = os.path.expanduser(sys.argv[2]); ST = np.load(os.path.expanduser(sys.argv[3])); OUT = os.path.expanduser(sys.argv[4])
os.makedirs(OUT, exist_ok=True); L = []
def out(*a):
    L.append(" ".join(str(x) for x in a)); print(L[-1], flush=True)
pct = lambda a: np.round(np.nanpercentile(a, [5, 25, 50, 75, 95]), 3).tolist()
Z = np.load(os.path.join(PREP, "prep.npz")); sid = Z["sid"].astype(np.int64); NS = len(sid)
o = np.argsort(ST["sid"]); j = np.clip(np.searchsorted(ST["sid"][o], sid), 0, len(o) - 1); has = ST["sid"][o][j] == sid; si = o[j]
g = lambda k: np.where(has, ST[k][si], np.nan)
c, ec, sg, n = g("c"), g("ec"), g("sg"), g("n")
valid = has & np.isfinite(c) & np.isfinite(ec) & (ec > 0) & np.isfinite(sg) & (n >= PAR["min_transits"])
out("D20 PREPARATION | D18 preparation", PREP, "| stars", NS, "| in the epoch photometry", int(has.sum()), "| with a chromatic index (>= %d clean transits)" % PAR["min_transits"], int(valid.sum()))
cg = (np.floor(Z["bprp"] / PAR["cell_bprp"]).astype(np.int64) * 1000 + np.floor(Z["g"] / PAR["cell_g"]).astype(np.int64))
cell = np.full(NS, -1, np.int64)
for u in np.unique(cg[valid]):
    m = np.where(valid & (cg == u))[0]
    if len(m) < PAR["cell_min"]:
        continue
    t = np.argsort(np.argsort(sg[m], kind="stable"), kind="stable") * 3 // len(m)
    cell[m] = u * 3 + t
small = valid & (cell < 0); valid &= cell >= 0
out("stars in colour x magnitude bins with fewer than %d measured stars (not scored): %d | scored stars: %d" % (PAR["cell_min"], int(small.sum()), int(valid.sum())))
cm = np.full(NS, np.nan); tot = np.full(NS, np.nan); z = np.full(NS, np.nan); q = np.zeros(NS); w = np.zeros(NS)
cells = np.unique(cell[valid]); zs = []; zp = [0]; rows = []
for u in cells:
    m = np.where(cell == u)[0]; med = np.median(c[m]); rs = 1.4826 * np.median(np.abs(c[m] - med))
    si2 = max(rs ** 2 - np.median(ec[m] ** 2), 0.0)
    cm[m] = med; tot[m] = np.sqrt(ec[m] ** 2 + si2); z[m] = (c[m] - med) / tot[m]
    r = np.argsort(np.argsort(z[m], kind="stable"), kind="stable"); q[m] = norm.ppf((r + 0.5) / len(m))
    w[m] = max(med, 0.0) / tot[m]
    zs.append(np.sort(z[m])); zp.append(zp[-1] + len(m)); rows.append((u, len(m), med, rs, np.sqrt(si2), np.median(ec[m])))
rows = np.array(rows)
out("cells", len(cells), "| stars per cell", pct(rows[:, 1]), "| cell median c", pct(rows[:, 2]), "| cells with median c <= 0 (weight 0): %d" % int((rows[:, 2] <= 0).sum()))
out("per-star total scatter of c", pct(tot[valid]), "| weight w", pct(w[valid]), "| z beyond 3: %.2f%%" % (100 * np.mean(np.abs(z[valid]) > 3)))
out("share of the total squared weight by apparent G: " + ", ".join("%s-%s: %.1f%% (%d stars)" % (lo, hi, 100 * (w[valid & (Z["g"] >= lo) & (Z["g"] < hi)] ** 2).sum() / (w ** 2).sum(),
    int((valid & (Z["g"] >= lo) & (Z["g"] < hi)).sum())) for lo, hi in ((0, 12), (12, 13), (13, 14), (14, 15), (15, 16), (16, 30))))
KS = (16, 32, 64); res = {}
for k in KS:
    mem = Z["idx"][:, :k]; W = w[mem]; sw = W.sum(axis=1); sw2 = (W * W).sum(axis=1)
    neff = np.where(sw2 > 0, sw * sw / np.maximum(sw2, 1e-30), 0.0); el = neff >= PAR["neff_frac"] * k
    res["neff%d" % k] = neff.astype("f4"); res["el%d" % k] = el
    out("GROUPS k=%d: effective number of weighted members %s | scored (>= %.0f): %s" % (k, pct(neff[Z["strat%d" % k] > 0]), PAR["neff_frac"] * k,
        {nm: "%d of %d" % (int((el & (Z["strat%d" % k] == s)).sum()), int((Z["strat%d" % k] == s).sum())) for s, nm in ((1, "N1"), (2, "N2"), (3, "C"))}))
np.savez(os.path.join(OUT, "d20prep.npz"), valid=valid, cell=cell, c=c, ec=ec, cm=cm, tot=tot, z=z, q=q.astype("f8"), w=w.astype("f8"),
         cells=cells, zsort=np.concatenate(zs), zptr=np.array(zp), **res)
json.dump(dict(PAR, d18_prep=PREP), open(os.path.join(OUT, "params.json"), "w"), indent=1)
open(os.path.join(OUT, "PREP_REPORT.txt"), "w").write("\n".join(L) + "\n")
out("PREP DONE")
