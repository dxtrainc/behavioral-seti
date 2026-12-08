# POST-HOC (written 2026-12-08, after the D20 result). A DESCRIPTION of the D20 leads, not a test.
# Nothing here changes a threshold, a family p-value or the registered outcome.
# Usage: d20_desc.py > D20_LEADS_DESC.txt
import os, numpy as np
H = os.path.expanduser
def load(prep, run):
    Z = np.load(prep, allow_pickle=True); Q = np.load(H("~/d20/runs/%s/d20prep.npz" % run)); R = np.load(H("~/d20/runs/%s/real.npz" % run))
    return Z, Q, R
def gstat(q, w):
    return float(-(w * q).sum() / np.sqrt((w ** 2).sum())) if (w ** 2).sum() > 0 else float("nan")
S = np.load(H("~/d20/star_table.npz")); so = np.argsort(S["sid"])
def st(sid, key):
    return S[key][so[np.searchsorted(S["sid"][so], sid)]]
print("D20 POST-HOC DESCRIPTION OF THE LEADS (not a test; written after the result)\n")

# ---- A. cluster members, pass KB sample (all gold) ----
Z, Q, R = load(H("~/d18/prep/B/prep.npz"), "KB"); v = Q["valid"]; q = np.where(v, Q["q"], 0.0); w = np.where(v, Q["w"], 0.0)
cn = Z["cl_name"]; has = cn != ""
print("A. CATALOGUED CLUSTER MEMBERS (pass KB sample). G = -sum(w q)/sqrt(sum w^2): positive = greyer than class; a null set of stars gives G ~ N(0,1)")
print("   all scored stars %d | cluster members %d: median q %.3f, G %.2f | non-members %d: median q %.3f, G %.2f" % (
    v.sum(), (v & has).sum(), np.median(q[v & has]), gstat(q[v & has], w[v & has]), (v & ~has).sum(), np.median(q[v & ~has]), gstat(q[v & ~has], w[v & ~has])))
names, cnt = np.unique(cn[v & has], return_counts=True); o = np.argsort(-cnt)
print("   cluster                    stars  median q   G      median dist (ly)  l      b")
for i in o[:25]:
    m = v & (cn == names[i])
    print("   %-24s %6d  %7.3f  %6.2f   %8.0f        %6.1f %6.1f" % (names[i], m.sum(), np.median(q[m]), gstat(q[m], w[m]), np.median(Z["d"][m]), np.median(Z["l"][m]), np.median(Z["b"][m])))
# members of the stratum-C groups above threshold
for k, cs in ((32, [3320761858777740928]), (64, [3222620516033755264, 3216669095815044096])):
    for c in cs:
        gi = np.where(Z["sid"][Z["live"]] == c)[0][0]; mem = Z["idx"][gi, :k]; nm, ct = np.unique(cn[mem], return_counts=True)
        print("   group %d k=%d: member cluster names %s" % (c, k, dict(zip([x or "(none)" for x in nm.tolist()], ct.tolist()))))

# ---- B. the opposite-side lead of pass K (N2, l ~323, b ~-65, ~830 ly) ----
Z, Q, R = load(H("~/d20/geom/K/prep.npz"), "K"); v = Q["valid"]; q = np.where(v, Q["q"], 0.0); w = np.where(v, Q["w"], 0.0)
print("\nB. OPPOSITE-SIDE LEAD OF PASS K (scan-matched stratum)")
thr = {32: 5.28, 64: 5.42}; un = set(); cen = []
for k in (32, 64):
    rows = np.where((Z["strat%d" % k] == 2) & Q["el%d" % k] & (-R["z%d" % k] > thr[k]))[0]
    for gi in rows:
        ci = Z["live"][gi]; cen.append(ci); un |= set(Z["idx"][gi, :k].tolist())
        print("   k=%d centre %d z %.2f | d %.0f ly l %.1f b %.1f ecl.lat %.1f" % (k, Z["sid"][ci], R["z%d" % k][gi], Z["d"][ci], Z["l"][ci], Z["b"][ci], Z["elat"][ci]))
un = np.array(sorted(un)); m = np.zeros(len(v), bool); m[un] = True; m &= v
print("   union of members: %d stars (%d scored) | median q %.3f | G %.2f | fraction with q < 0: %.2f" % (len(un), m.sum(), np.median(q[m]), gstat(q[m], w[m]), np.mean(q[m] < 0)))
for key, lab in (("ntot", "transits"), ("n", "clean transits"), ("sg", "G scatter (mag)"), ("ec", "error of c")):
    a = st(Z["sid"][m], key); b = st(Z["sid"][v], key)
    print("   %-16s members median %.4g | whole sample median %.4g" % (lab, np.nanmedian(a), np.nanmedian(b)))
print("   members: median c %.3f | median cell median %.3f | median G mag %.2f | median BP-RP %.2f | median period %.1f d" % (
    np.median(Q["c"][m]), np.median(Q["cm"][m]), np.median(Z["g"][m]), np.median(Z["bprp"][m]), np.median(Z["P"][m])))
c0 = Z["xyz"][cen].mean(0); dist = np.linalg.norm(Z["xyz"][Z["live"]] - c0, axis=1)
for k in (16, 32, 64):
    for s, nm in ((1, "N1"), (2, "N2")):
        rows = (Z["strat%d" % k] == s) & Q["el%d" % k] & (dist < 150)
        if rows.sum():
            zz = R["z%d" % k][rows]; print("   groups centred within 150 ly of the lead, %s k=%d: %d | z median %.2f min %.2f max %.2f" % (nm, k, rows.sum(), np.median(zz), zz.min(), zz.max()))
        else:
            print("   groups centred within 150 ly of the lead, %s k=%d: none" % (nm, k))
# sky neighbourhood irrespective of distance: stars within 6 deg of the lead direction
l0, b0 = np.radians(np.median(Z["l"][cen])), np.radians(np.median(Z["b"][cen])); L = np.radians(Z["l"]); B = np.radians(Z["b"])
sep = np.degrees(np.arccos(np.clip(np.sin(b0) * np.sin(B) + np.cos(b0) * np.cos(B) * np.cos(L - l0), -1, 1)))
for lo, hi in ((0, 500), (500, 700), (700, 950), (950, 1305)):
    mm = v & (sep < 6) & (Z["d"] >= lo) & (Z["d"] < hi)
    print("   stars within 6 deg of the lead direction, distance %d-%d ly: %d | median q %.3f | G %.2f" % (lo, hi, mm.sum(), np.median(q[mm]) if mm.sum() else np.nan, gstat(q[mm], w[mm])))
# the D18 near-threshold unison group (scan-matched, 690 ly, l 321.3 b -70.6)
ZB = np.load(H("~/d18/prep/B/prep.npz"), allow_pickle=True); RB = np.load(H("~/d18/runs/B/real.npz"))
key = [x for x in RB.keys() if x.startswith("2_a16") or x == "a16"]
print("   D18 real.npz keys (for the record):", list(RB.keys())[:12])
cand = np.where((np.abs(ZB["l"][ZB["live"]] - 321.3) < 0.06) & (np.abs(ZB["b"][ZB["live"]] + 70.6) < 0.06) & (np.abs(ZB["d"][ZB["live"]] - 690) < 3))[0]
for gi in cand:
    mem = ZB["sid"][ZB["idx"][gi, :16]]; sh = np.isin(mem, Z["sid"][un]).sum(); ci = ZB["live"][gi]
    print("   D18 group centre %d (d %.0f l %.1f b %.1f): members shared with the D20 lead union: %d of 16 | centre separation %.0f ly" % (
        ZB["sid"][ci], ZB["d"][ci], ZB["l"][ci], ZB["b"][ci], sh, np.linalg.norm(ZB["xyz"][ci] - c0)))
