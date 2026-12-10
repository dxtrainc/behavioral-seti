#!/usr/bin/env python3
"""D21 part A: TESS-to-Gaia amplitude ratio of the two D20 lead targets.
r   = ln(TESS median amplitude / intrinsic Gaia G scatter), intrinsic = sg * sqrt(1 - eg^2 / sg^2) (the D20 attenuation)
rho = normal score of the rank of r inside the star's cell (BP-RP 0.2 x apparent G 0.5 x tercile of G scatter)
R   = sum(rho) / sqrt(n) over a target's scored stars; donor p: each star's rho replaced by a donor's, 10,000 times;
      registered p: the rank of the target's donor p among the donor p of n_mock matched mock sets of comparison stars
Modes:
  power  target stars are removed BEFORE any amplitude is used; mock targets of comparison stars, shifted and unshifted
  gate   mock targets, unshifted only (G3)
  real   the two targets; refuses unless SEALED_OK and GATES_OK exist in the run directory
Usage: d21a.py <mode> <params.json> <targets.npz> <out_dir>"""
import os, sys, json, numpy as np
from scipy.stats import norm, kstest
import pyarrow.feather as pf
H = os.path.expanduser
MODE = sys.argv[1]; PAR = json.load(open(sys.argv[2])); TG = np.load(sys.argv[3]); OUT = H(sys.argv[4]); os.makedirs(OUT, exist_ok=True); L = []
def out(*a):
    L.append(" ".join(str(x) for x in a)); print(L[-1], flush=True)
if MODE == "real" and not (os.path.exists(os.path.join(OUT, "SEALED_OK")) and os.path.exists(os.path.join(OUT, "GATES_OK"))):
    sys.exit("REFUSED: the registration is not sealed or the gates have not passed")
pct = lambda a: np.round(np.nanpercentile(a, [5, 25, 50, 75, 95]), 3).tolist()

# ---- comparison sample: D18 pass-A sample (contains passes B and K) x D20 star table x TARS ----
Z = np.load(H("~/d18/prep/A/prep.npz"), allow_pickle=True); sid = Z["sid"].astype(np.int64); NS = len(sid)
ST = np.load(H("~/d20/star_table.npz")); o = np.argsort(ST["sid"]); j = np.clip(np.searchsorted(ST["sid"][o], sid), 0, len(o) - 1)
has = ST["sid"][o][j] == sid; g = lambda k: np.where(has, ST[k][o[j]], np.nan)
sg, eg, ncl = g("sg"), g("eg"), g("n")
with np.errstate(invalid="ignore", divide="ignore"):
    att = 1 - eg ** 2 / sg ** 2
    gaia_ok = has & np.isfinite(sg) & (sg > 0) & (ncl >= PAR["min_transits"]) & (att > 0.05)
    sint = sg * np.sqrt(np.where(att > 0.05, att, np.nan))
tgt = np.zeros(NS, np.int8); k = np.searchsorted(sid[np.argsort(sid)], TG["sid"]); so = np.argsort(sid); assert (sid[so][k] == TG["sid"]).all()
tgt[so[k]] = TG["target"]
T = pf.read_table(H("~/d19/ext/tars_table_2.feather"), columns=["dr3_source_id", "adopted_period", "median_amplitude", "final_n_contams", "n_secs"])
T = {c: T.column(c).to_numpy(zero_copy_only=False) for c in T.column_names}
m = np.isin(T["dr3_source_id"], sid); T = {c: v[m] for c, v in T.items()}
oo = np.lexsort((-T["n_secs"], T["dr3_source_id"])); T = {c: v[oo] for c, v in T.items()}     # a star listed twice: the entry with more sectors
m = np.r_[True, T["dr3_source_id"][1:] != T["dr3_source_id"][:-1]]; T = {c: v[m] for c, v in T.items()}
ti = so[np.searchsorted(sid[so], T["dr3_source_id"])]
amp = np.full(NS, np.nan); per = np.full(NS, np.nan); nc = np.full(NS, np.nan)
amp[ti] = T["median_amplitude"]; per[ti] = T["adopted_period"]; nc[ti] = T["final_n_contams"]
if MODE != "real":
    amp[tgt > 0] = np.nan          # the targets' TESS amplitudes are never used outside the real run
tess_any = np.isfinite(per) & np.isfinite(amp) & (amp > 0) if MODE == "real" else None
ok = gaia_ok & np.isfinite(per) & np.isfinite(amp) & (amp > 0) & (nc == 0)
out("D21 PART A | mode", MODE, "| pass-A stars", NS, "| in the D20 star table with a usable G scatter", int(gaia_ok.sum()),
    "| in TARS", len(ti), "| comparison stars (period, amplitude, no contaminating neighbour, usable G scatter)", int(ok.sum()))
r = np.full(NS, np.nan); r[ok] = np.log(amp[ok] / sint[ok])

# ---- cells ----
cb = np.floor(Z["bprp"] / PAR["cell_bprp"]).astype(np.int64); cgm = cb * 1000 + np.floor(Z["g"] / PAR["cell_g"]).astype(np.int64)
cell = np.full(NS, -1, np.int64); ter = np.full(NS, -1, np.int8)
for u in np.unique(cgm[ok]):
    m = np.where(ok & (cgm == u))[0]
    if len(m) < PAR["cell_min"]:
        continue
    t = np.argsort(np.argsort(sg[m], kind="stable"), kind="stable") * 3 // len(m); cell[m] = u * 3 + t; ter[m] = t
sc = ok & (cell >= 0); rho = np.full(NS, np.nan); CS = {}; wid = []
for u in np.unique(cell[sc]):
    m = np.where(cell == u)[0]; rr = np.sort(r[m]); CS[u] = rr
    rho[m] = norm.ppf((np.argsort(np.argsort(r[m], kind="stable"), kind="stable") + 0.5) / len(m))
    wid.append(1.4826 * np.median(np.abs(rr - np.median(rr))))
out("scored stars", int(sc.sum()), "| cells", len(CS), "| stars per cell", pct([len(v) for v in CS.values()]), "| robust scatter of r inside a cell", pct(wid))
def rho_shift(i, d):
    """normal score of star i's r + d among the other stars of its cell"""
    rr = CS[cell[i]]; n = len(rr); pos = np.searchsorted(rr, r[i] + d) - (1 if d > 0 else 0)
    return norm.ppf((np.clip(pos, 0, n - 1) + 0.5) / n)

# ---- geometry ----
XYZ = Z["xyz"].astype("f8"); UV = XYZ / np.linalg.norm(XYZ, axis=1)[:, None]; ELAT = Z["elat"]; COSP = np.cos(np.radians(PAR["pool_deg"]))
def far_from(members):
    """True for stars more than pool_excl_ly from every star of the list"""
    f = np.ones(NS, bool)
    for i in members:
        f &= ((XYZ - XYZ[i]) ** 2).sum(axis=1) > PAR["pool_excl_ly"] ** 2
    return f
def pools(stars, far):
    P = []; nfb = 0
    for i in stars:
        p = np.where(sc & far & (cb == cb[i]) & (ter == ter[i]) & (UV @ UV[i] > COSP))[0]
        if len(p) < PAR["pool_min"]:
            p = np.where(sc & far & (cell == cell[i]) & (np.abs(ELAT - ELAT[i]) <= PAR["fallback_elat"]))[0]; nfb += 1
        P.append(p)
    return P, nfb
def test(vals, PL, rng, sign):
    """vals: rho of the stars; PL: their donor pools (from pools()); sign +1: high R is extreme, -1: low R.
    Returns R and D = sign * (R - mean of the donor null) / (sd of the donor null): large D = extreme on the predicted side"""
    keep = [a for a, p in enumerate(PL) if len(p) > 0]
    if len(keep) < 3:
        return np.nan, np.nan
    n = len(keep); R = vals[keep].sum() / np.sqrt(n); N = np.zeros(PAR["n_null"])
    for a in keep:
        N += rho[PL[a][rng.integers(0, len(PL[a]), PAR["n_null"])]]
    N /= np.sqrt(n)
    return R, float(sign * (R - N.mean()) / N.std(ddof=1))
def mock_set(tcell, cand, far_mock, rng):
    """a compact set of comparison stars with the target's cell mix: for each target cell, the unused scored star of that
    cell nearest (3-D) to a random centre"""
    c0 = cand[rng.integers(len(cand))]; d2 = ((XYZ - XYZ[c0]) ** 2).sum(axis=1); used = np.zeros(NS, bool); mock = []
    for u in tcell:
        m = np.where(sc & far_mock & (cell == u) & ~used)[0]
        if not len(m):
            return None, None
        b = m[np.argmin(d2[m])]; used[b] = True; mock.append(b)
    mock = np.array(mock); return mock, float(np.sqrt(np.max(d2[mock])))
def target_cells(members):
    """the target's stars that pass every cut needing no amplitude value, and the cell each would fall in"""
    tm = members[gaia_ok[members] & np.isfinite(per[members]) & (nc[members] == 0)]
    tm = tm[np.array([np.any(sc & (cgm == cgm[i])) for i in tm], bool)]; tcell = []
    for i in tm:
        m = np.where(sc & (cgm == cgm[i]))[0]; t = min(int(np.searchsorted(np.sort(sg[m]), sg[i]) * 3 // len(m)), 2); tcell.append(cgm[i] * 3 + t)
    return tm, np.array(tcell)

TARGETS = {"B": (1, -1, float(TG["dc_B"])), "C": (2, +1, float(TG["dc_C"]))}
ALLT = np.where(tgt > 0)[0]; FAR_ALL = far_from(ALLT)
RES = {}; DIST = Z["d"].astype("f8"); far_mock = np.ones(NS, bool)
for i in ALLT:
    far_mock &= ((XYZ - XYZ[i]) ** 2).sum(axis=1) > PAR["mock_excl_ly"] ** 2
# The donor null alone gives too many small p for compact sets of comparison stars (measured before sealing), so the
# registered p is CALIBRATED: the target's D (its R standardised by its own donor null) is ranked among the D of n_mock
# matched mock sets: p = (1 + number of mock sets with D >= the target's) / (1 + n_mock).
ONLY = os.environ.get("D21_ONLY", "")
SH = {"gate": [0.0], "real": [0.0], "power": [0.0, None, 0.05, 0.1, 0.2, 0.3, 0.5, 0.8]}[MODE]     # None = the expected shift
for name, (code, sign, dc) in TARGETS.items():
    if ONLY and name != ONLY:
        continue
    members = np.where(tgt == code)[0]; rng = np.random.default_rng([PAR["seed"], code, 1])
    if MODE == "real":
        tm = members[sc[members]]; tcell = cell[tm]
    else:
        tm, tcell = target_cells(members)
    dmed = np.median(DIST[members]); exp = PAR["shift_per_dc"] * dc
    out("\nTARGET %s: %d stars | scored%s: %d | expected shift of r: %+.3f (dc %+.3f) | predicted side: %s" % (
        name, len(members), "" if MODE == "real" else " (as far as can be told without their amplitudes)", len(tm), exp, dc, "high" if sign > 0 else "low"))
    cand = np.where(sc & far_mock & (np.abs(DIST - dmed) <= PAR["mock_dist_frac"] * dmed))[0]
    shifts = [exp if s is None else sign * s for s in SH]; lab = ["expected" if s is None else "%.2f" % s for s in SH]
    PV = {l: [] for l in lab}; pool_n = []; fb = 0; nop = 0; rad = []; nm = 0; tries = 0
    while nm < PAR["n_mock"] and tries < 20 * PAR["n_mock"]:
        tries += 1; mock, rd = mock_set(tcell, cand, far_mock, rng)
        if mock is None:
            continue
        PL, nfb = pools(mock, far_from(mock) & FAR_ALL); rad.append(rd); nm += 1
        pool_n += [len(p) for p in PL if len(p)]; fb += nfb; nop += sum(len(p) == 0 for p in PL)
        for s, l in zip(shifts, lab):
            vals = rho[mock] if s == 0 else np.array([rho_shift(i, s) for i in mock])
            PV[l].append(test(vals, PL, np.random.default_rng([PAR["seed"], code, 2, nm]), sign)[1])
    out("   mock sets %d (of %d tried) | radius of a mock (ly) %s | donors per star %s | stars on the fallback pool %.1f%% | stars with no pool %d" % (
        nm, tries, pct(rad), pct(pool_n), 100.0 * fb / max(len(pool_n) + nop, 1), nop))
    d0 = np.array(PV["0.00"]); d0 = d0[np.isfinite(d0)]; pn = norm.sf(d0)
    out("   unshifted mock sets, D read as a normal deviate: p below %.3f in %d of %d (%.2f%%) | below 0.05 in %.1f%% | sd of D %.3f | KS test of uniformity p = %.2g" % (
        PAR["alpha_each"], int((pn < PAR["alpha_each"]).sum()), len(pn), 100 * np.mean(pn < PAR["alpha_each"]), 100 * np.mean(pn < 0.05), d0.std(ddof=1), kstest(pn, "uniform").pvalue))
    RES[name] = {"n_scored": int(len(tm)), "expected_shift": exp, "uncalibrated_below_alpha": float(np.mean(pn < PAR["alpha_each"])), "sd_D": float(d0.std(ddof=1))}
    if MODE == "real":
        PL, nfb = pools(tm, FAR_ALL); R, D = test(rho[tm], PL, np.random.default_rng([PAR["seed"], code, 0]), sign)
        pc = float((1 + np.sum(d0 >= D)) / (1 + len(d0)))
        out("   REAL: with a TESS period and amplitude %d | scored %d | R %+.3f | D %+.3f | CALIBRATED p (one-sided, %s) %.4f | fallback %d | no pool %d" % (
            int(tess_any[members].sum()), len(tm), R, D, "high" if sign > 0 else "low", pc, nfb, sum(len(p) == 0 for p in PL)))
        out("   median rho %.3f | median r minus cell median %.3f" % (np.median(rho[tm]), np.median([r[i] - np.median(CS[cell[i]]) for i in tm])))
        RES[name].update(R=float(R), D=D, p=pc)
    elif MODE == "gate":
        ev = np.arange(len(d0)) % 2 == 0; cal = np.sort(d0[ev]); pc = (1 + len(cal) - np.searchsorted(cal, d0[~ev], side="left")) / (1 + len(cal)); ks = kstest(pc, "uniform").pvalue
        out("   G3: calibrated p of the odd-numbered sets against the even-numbered: below %.3f in %.2f%% | KS p = %.3f" % (PAR["alpha_each"], 100 * np.mean(pc < PAR["alpha_each"]), ks))
        RES[name].update(g3_ks=float(ks), g3_below=float(np.mean(pc < PAR["alpha_each"])))
    else:
        # calibration from the even-numbered mock sets, recovery measured on the odd-numbered ones
        ev = np.arange(len(d0)) % 2 == 0; cal = np.sort(d0[ev])
        pcal = lambda d: (1 + len(cal) - np.searchsorted(cal, d, side="left")) / (1 + len(cal))
        out("   calibrated p of the unshifted odd-numbered sets: below %.3f in %.2f%% | below 0.05 in %.1f%% | KS p = %.3f" % (
            PAR["alpha_each"], 100 * np.mean(pcal(d0[~ev]) < PAR["alpha_each"]), 100 * np.mean(pcal(d0[~ev]) < 0.05), kstest(pcal(d0[~ev]), "uniform").pvalue))
        for l in lab[1:]:
            d = np.array(PV[l])[~ev]; rec = float(np.mean(pcal(d) < PAR["alpha_each"]))
            out("   shift %-8s (%+.3f in r, predicted direction): calibrated p below %.3f in %.1f%% of %d" % (l, shifts[lab.index(l)], PAR["alpha_each"], 100 * rec, len(d)))
            RES[name]["recovery_" + l] = rec
json.dump(RES, open(os.path.join(OUT, "%s%s.json" % (MODE, ONLY)), "w"), indent=1)
open(os.path.join(OUT, "PARTA_%s%s.txt" % (MODE.upper(), ONLY)), "w").write("\n".join(L) + "\n")
