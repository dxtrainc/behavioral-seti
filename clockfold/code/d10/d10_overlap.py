"""D10 reconnaissance: DAY COUNTS ONLY (no statistic). For each fix, how many shared days would each of the 53 blocked
pairs of the 30-observable sweep have (gate: >= 2000)."""
import os, numpy as np, datetime as dt, itertools
from pyhdf.HDF import HDF, HC
from pyhdf.VS import VS  # noqa: F401  (registers the VS interface)
H = os.path.expanduser("~"); D = H + "/d10/data"
def days_from_npz(nm):
    z = np.load(H + "/chan/%s.npz" % nm); m = np.isfinite(z["v"]); return set(np.round(z["jd"][m]).astype(int))
def jd(d): return (d - dt.date(2000, 1, 1)).days + 2451545
# partners and retired channels as the sweep had them
CAK = ["cak_emdx", "cak_k2vk3", "cak_k3", "cak_delk1"]
SW = ["swics_o7to6", "swics_c6to5", "swics_avqfe", "swics_fetoo", "swics_avqsi", "swics_hetoo", "swics_avqo", "swics_ctoo"]
S = {n: days_from_npz(n) for n in CAK + SW + ["cme_rate", "cme_speed"]}
mg = np.loadtxt(H + "/mgii.csv", delimiter=",", skiprows=1); S["MgII"] = set(np.round(mg[np.isfinite(mg[:, 1]) & (mg[:, 1] > 0), 0]).astype(int))
# Lyman-alpha composite (LISIRD), days since 1947-01-01T12 -> JD
l = np.genfromtxt(H + "/d9/data/lya_composite.csv", delimiter=",", skip_header=1)
S["LYA_comp"] = set(np.round(l[np.isfinite(l[:, 1]) & (l[:, 1] > 0), 0] + 2432187).astype(int))
# ISS Ca II K daily
iss = np.genfromtxt(D + "/iss_cak_l3.dat", comments="#", usecols=(0,))
S["ISS"] = set(jd(dt.date(int(str(int(v))[:4]), int(str(int(v))[4:6]), int(str(int(v))[6:8]))) for v in iss)
# SWICS 2.0 daily from 2-h, qf 0, >= 6 of 12 per day
sw2 = {k: set() for k in ("O7to6", "C6to5", "FetoO", "avqFe")}
for y in range(2012, 2026):
    h = HDF(D + "/ss2_2hr_%d.hdf" % y, HC.READ); vs = h.vstart(); vd = vs.attach(vs.next(-1))
    n, _, fields, _, _ = vd.inquire(); a = np.array(vd.read(n), dtype=object); vd.detach(); vs.end(); h.close()
    col = {f: i for i, f in enumerate(fields)}
    if y == 2012: print("SWICS 2.0 fields:", ", ".join(fields))
    yr = np.array([float(r[col["year"]]) for r in a]); doy = np.array([float(r[col["day"]]) for r in a])
    dd = np.floor(doy).astype(int)
    for k in sw2:
        qk = [f for f in fields if f.lower() == ("qf_" + k).lower()]
        v = np.array([float(r[col[k]]) for r in a]); q = np.array([float(r[col[qk[0]]]) for r in a]) if qk else np.zeros_like(v)
        ok = (v > -1e3) & (q == 0)
        for d0 in np.unique(dd[ok]):
            if (ok & (dd == d0)).sum() >= 6: sw2[k].add(jd(dt.date(int(yr[0]), 1, 1)) + d0 - 1)
MAP = {"swics_o7to6": "O7to6", "swics_c6to5": "C6to5", "swics_fetoo": "FetoO", "swics_avqfe": "avqFe"}
def span(s): s = sorted(s); return "%s..%s" % (dt.date(2000, 1, 1) + dt.timedelta(days=int(s[0]) - 2451545), dt.date(2000, 1, 1) + dt.timedelta(days=int(s[-1]) - 2451545))
print("ISS days %d (%s); SacPeak CaK days %d (%s); union %d" % (len(S["ISS"]), span(S["ISS"]), len(S["cak_emdx"]), span(S["cak_emdx"]), len(S["ISS"] | S["cak_emdx"])))
print("ISS & SacPeak common days (for calibration): %d" % len(S["ISS"] & S["cak_emdx"]))
for k, v in sw2.items(): print("SWICS 2.0 %-6s days %d (%s)" % (k, len(v), span(v)))
print("LYA composite days %d (%s)" % (len(S["LYA_comp"]), span(S["LYA_comp"])))
def row(lbl, a, b): n = len(a & b); return "%-38s %5d %s" % (lbl, n, "OK" if n >= 2000 else "--")
print("\n(1) Lyman-alpha composite in place of the GOES-built series (13 pairs):")
for p in ["MgII"] + CAK + SW: print("   ", row("LYA_comp x " + p, S["LYA_comp"], S[p]))
cakB = S["cak_emdx"] | S["ISS"]
print("\n(2) Ca II K x CME (8 pairs): ISS alone / Sac Peak + ISS bridged")
for p in ("cme_rate", "cme_speed"): print("   ", row("ISS x " + p, S["ISS"], S[p]), "|", row("bridged x " + p, cakB, S[p]))
print("\n(3) Ca II K x SWICS (32 pairs = 4 CaK indices x 8): per SWICS channel")
for p in SW:
    swB = S[p] | (sw2[MAP[p]] if p in MAP else set())
    print("   ", row("bridged CaK x " + p + (" (1.1+2.0)" if p in MAP else " (1.1 only)"), cakB, swB), "|", row("ISS x " + p + (" 2.0" if p in MAP else ""), S["ISS"], sw2[MAP[p]] if p in MAP else S[p]))
