#!/usr/bin/env python3
"""D19 preparation (clock-free; D18 code with a TESS/TARS front end). Builds the sample, the class residual u, the spike list, the groups, the strata, the
control pools and the readout orders. Uses positions, photometry, kinematics and ONE-STAR period quantities only.
It never computes a statistic that combines the periods of two or more stars of a group.
Usage: d19_prep.py <params.json> <tars|agree> <d18_census_dir> <out_dir>"""
import os, sys, json, glob, gzip, csv, math
import numpy as np
from scipy.spatial import cKDTree

PAR = json.load(open(sys.argv[1]))
TAG = sys.argv[2]
CEN = os.path.expanduser(sys.argv[3])
OUT = os.path.expanduser(sys.argv[4])
D19 = os.path.expanduser("~/d18")
os.makedirs(OUT, exist_ok=True)
LY = 3.26156
KS = (16, 32, 64)
LOG = []


def out(*a):
    line = " ".join(str(x) for x in a)
    LOG.append(line)
    print(line, flush=True)


def pct(x, qs=(1, 10, 50, 90, 99)):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return ("n=%d " % len(x) + " ".join("%g" % v for v in np.round(np.percentile(x, qs), 4))) if len(x) else "n=0"


out("D19 PREP", TAG, "params", json.dumps(PAR, sort_keys=True))
# ---------- D19 front end: the TESS All-Sky Rotation Survey (TARS v2, table 2) ----------
import pyarrow.feather as pf
from astropy.coordinates import SkyCoord
import astropy.units as au
T = pf.read_table(os.path.expanduser("~/d19/ext/tars_table_2.feather"), columns=["dr3_source_id", "ra", "dec", "parallax", "pmra",
    "pmdec", "Tmag", "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "ruwe", "non_single_star", "adopted_period",
    "adopted_period_unc", "flag_possible_binary", "final_n_contams", "flag_one_cvz_sector", "flag_doubled_period", "n_secs", "sector_periods"])
A = {n: np.asarray(T.column(n).to_numpy(zero_copy_only=False)) for n in T.column_names if n != "sector_periods"}
SP = T.column("sector_periods").to_pylist()
N0 = len(A["ra"])
A["sid"] = A["dr3_source_id"].astype(np.int64); A["plx"] = A["parallax"]; A["g"] = A["phot_g_mean_mag"]
A["bprp"] = A["phot_bp_mean_mag"] - A["phot_rp_mean_mag"]; A["P"] = A["adopted_period"]
# agreeing sectors: sector periods within 20% of the adopted period; s = their scatter / P (needs >= 2)
nag = np.zeros(N0, np.int32); sst = np.full(N0, np.nan)
for i, sp in enumerate(SP):
    if sp and "," in sp:
        v = np.array([float(x) for x in sp.split(",") if x not in ("", "nan")]); v = v[np.abs(v / A["P"][i] - 1) < 0.2]
        nag[i] = len(v)
        if len(v) >= 2:
            sst[i] = v.std(ddof=1) / A["P"][i]
    elif sp:
        nag[i] = 1
A["nag"] = nag
# Gaia DR4 census (D19 download D1): real parallax errors where the star is in it, and the Gaia period for the
# agreement subset. Elsewhere the parallax error is the census median at the G magnitude of the star (0.25-mag bins).
CZ = np.load(os.path.join(CEN, "c0_stars.npz"))
o = np.argsort(CZ["sid"]); j = np.searchsorted(CZ["sid"][o], A["sid"]); j[j >= len(o)] = 0
inC = CZ["sid"][o][j] == A["sid"]; ci = o[j]
gb = np.clip(((CZ["g"] - 5.0) / 0.25).astype(int), 0, 63); rel = np.full(64, np.nan)
for q in range(64):
    mm = gb == q
    if mm.sum() >= 50:
        rel[q] = np.median(CZ["plxe"][mm])
okr = np.isfinite(rel); rel = np.interp(np.arange(64), np.where(okr)[0], rel[okr])
A["plxe"] = np.where(inC, CZ["plxe"][ci], rel[np.clip(((np.nan_to_num(A["g"], nan=20.0) - 5.0) / 0.25).astype(int), 0, 63)])
Pgaia = np.where(inC, CZ["P"][ci], np.nan)
agree = np.isfinite(Pgaia) & (Pgaia > 0) & (np.abs(np.log(A["P"] / np.where(Pgaia > 0, Pgaia, 1.0))) < 0.1)
out("TARS rows", N0, "| in the Gaia DR4 census", int(inC.sum()), "| Gaia period agrees within 10%:", int(agree.sum()))
sc = SkyCoord(ra=A["ra"] * au.deg, dec=A["dec"] * au.deg)
A["l"] = sc.galactic.l.deg; A["b"] = sc.galactic.b.deg; A["elat"] = sc.barycentrictrueecliptic.lat.deg
A["rv"] = np.full(N0, np.nan); A["rve"] = np.full(N0, np.nan); A["ntr"] = A["n_secs"].astype(float); A["sag"] = sst

# ---------- sample ----------
d_ly = 1000.0 / A["plx"] * LY
poe = A["plx"] / A["plxe"]
los = d_ly / poe
MG = A["g"] + 5 * np.log10(A["plx"] / 100.0)
c = {}
c["S1"] = (A["plx"] > PAR["plx_min"]) & (poe > PAR["poe_min"])
c["S2"] = c["S1"] & (A["P"] >= PAR["p_min"]) & (A["P"] <= PAR["p_max"])
c["S3"] = c["S2"] & ~A["flag_possible_binary"].astype(bool) & ~A["flag_one_cvz_sector"].astype(bool) & (A["final_n_contams"] <= PAR["contam_max"])
if TAG == "agree":
    c["S3g"] = c["S3"] & agree
c["S5a"] = c[list(c)[-1]] & (A["ruwe"] < 1.4) & (A["non_single_star"] == 0) & np.isfinite(A["bprp"]) & np.isfinite(A["g"]) & np.isfinite(A["pmra"])
# close pairs: TESS pixels are 21 arcsec, so two catalogue stars close together on the sky can be given the same signal.
# Every star with another star of the cut sample within pair_sep_arcsec is removed (both members).
mi = np.where(c["S5a"])[0]
ua = np.radians(A["ra"][mi]); ud = np.radians(A["dec"][mi])
tp = cKDTree(np.c_[np.cos(ud) * np.cos(ua), np.cos(ud) * np.sin(ua), np.sin(ud)])
prs = tp.query_pairs(2 * math.sin(math.radians(PAR["pair_sep_arcsec"] / 3600.0) / 2), output_type="ndarray")
bad = np.zeros(N0, bool); bad[mi[np.unique(prs)]] = True
c["S5p"] = c["S5a"] & ~bad
last = "S5p"
m = c[last]
cb = np.clip(np.floor(np.nan_to_num(A["bprp"]) / 0.1).astype(int), 0, 59)
ridge = np.full(60, np.nan)
for b in range(60):
    mm = m & (cb == b)
    if mm.sum() >= 50:
        ridge[b] = np.median(MG[mm])
good = np.isfinite(ridge)
ridge_i = np.interp(np.arange(60), np.where(good)[0], ridge[good])
c["S6"] = m & (MG > ridge_i[cb] - PAR["pms_dmag"]) & (MG < ridge_i[cb] + PAR["below_dmag"])
out("CUT TABLE: all %d" % N0, "|", " | ".join("%s %d" % (k, v.sum()) for k, v in c.items()))
S = c["S6"]
ids = np.where(S)[0]
n = len(ids)
G = {k: A[k][ids] for k in ("sid", "ra", "dec", "l", "b", "elat", "plx", "plxe", "pmra", "pmdec", "rv", "g", "bprp", "ntr", "P",
                             "nag", "sag", "rve", "Tmag")}
# quality class for the control pools: multi-sector agreement (0/1) and apparent TESS magnitude bin (so that the
# scan-matched controls are also matched in brightness, hence roughly in distance: the D19 family-S lesson)
tb = np.digitize(G["Tmag"], PAR["tmag_bins"])
G["qual"] = ((G["nag"] >= 2).astype(np.int8) + 2 * tb).astype(np.int8)
G["d"] = d_ly[ids]; G["los"] = los[ids]; G["MG"] = MG[ids]
kep = (G["ra"] > 279.5) & (G["ra"] < 302.0) & (G["dec"] > 36.0) & (G["dec"] < 53.0)
out("sample", TAG, n, "| Kepler-box stars:", int(kep.sum()), "| distance percentiles", pct(G["d"]))
out("  multi-sector agreeing (>= 2 sectors within 20%%): %d | doubled-period flag: %d | in the Gaia census: %d | Gaia agrees: %d" % (
    (G["nag"] >= 2).sum(), A["flag_doubled_period"][ids].astype(bool).sum(), inC[ids].sum(), agree[ids].sum()))
out("  quality classes (multi + 2 x Tmag bin):", np.bincount(G["qual"]).tolist(), "| parallax error from the magnitude relation: %d stars" % (~inC[ids]).sum())
out("  line-of-sight error percentiles (ly):", pct(G["los"]))
out("  per shell:", [(lo, hi, int(((G["d"] >= lo) & (G["d"] < hi)).sum())) for lo, hi in [(0, 200), (200, 400), (400, 700), (700, 1000), (1000, 1305)]])
bands = [(0, 15), (15, 30), (30, 42), (42, 48), (48, 60), (60, 90.01)]
band = np.zeros(n, np.int8)
for i, (lo, hi) in enumerate(bands):
    band[(np.abs(G["elat"]) >= lo) & (np.abs(G["elat"]) < hi)] = i
out("  per |ecliptic latitude| band:", [int((band == i).sum()) for i in range(6)])
eP = A["adopted_period_unc"][ids] / G["P"]
eP = np.where(np.isfinite(eP) & (eP > 0), eP, np.nanmedian(eP[eP > 0]))
out("  e_P/P percentiles:", pct(eP), "| period percentiles (d):", pct(G["P"]))
sstab = G["sag"]                                                  # scatter of agreeing sector periods / P (NaN: < 2 sectors)
lp = np.log10(G["P"])

# ---------- spike list (one-star period histogram) ----------
edges = np.arange(0.0, math.log10(PAR["p_max"]) + 0.0051, 0.005)
spike_bins = np.zeros(len(edges) - 1, bool)
for i in list(range(6)) + [-1]:
    mm = (band == i) if i >= 0 else np.ones(n, bool)
    h, _ = np.histogram(lp[mm], edges)
    for j in range(len(h)):
        a, b = max(0, j - 12), min(len(h), j + 13)
        nb = np.r_[h[a:max(a, j - 2)], h[j + 3:b]]
        if len(nb) >= 8 and h[j] >= 30 and h[j] > PAR["spike_factor"] * max(np.median(nb), 1):
            spike_bins[j] = True
for p in PAR["spike_documented"]:
    if PAR["p_min"] <= p <= PAR["p_max"]:
        spike_bins[min(len(spike_bins) - 1, int(math.log10(p) / 0.005))] = True
hw = PAR["spike_halfwidth_bins"]
wide = np.zeros_like(spike_bins)
for j in np.where(spike_bins)[0]:
    wide[max(0, j - hw):j + hw + 1] = True
spike = wide[np.clip((lp / 0.005).astype(int), 0, len(wide) - 1)]
runs = []
j = 0
while j < len(wide):
    if wide[j]:
        k2 = j
        while k2 + 1 < len(wide) and wide[k2 + 1]:
            k2 += 1
        runs.append((round(10 ** edges[j], 3), round(10 ** edges[k2 + 1], 3)))
        j = k2 + 1
    else:
        j += 1
out("SPIKE LIST: %d seed bins, %d period windows (d): %s" % (spike_bins.sum(), len(runs), runs))
out("  stars with a period inside the spike list: %d (%.2f%%)" % (spike.sum(), 100 * spike.mean()))

# ---------- class residual u ----------
cbs = np.clip(np.floor(G["bprp"] / PAR["cell_bprp"]).astype(int), 0, 99)
mgs = np.clip(np.floor((G["MG"] + 5) / PAR["cell_mg"]).astype(int), 0, 99)
cell = cbs * 100 + mgs
uc, inv, cnt = np.unique(cell, return_inverse=True, return_counts=True)
medc = np.array([np.median(lp[inv == i]) if cnt[i] >= PAR["cell_min"] else np.nan for i in range(len(uc))])
ucb, invb, cntb = np.unique(cbs, return_inverse=True, return_counts=True)
medb = np.array([np.median(lp[invb == i]) if cntb[i] >= PAR["cell_min"] else np.median(lp) for i in range(len(ucb))])
ref = np.where(np.isfinite(medc[inv]), medc[inv], medb[invb])
u = lp - ref
out("class cells: %d (>= %d stars: %d); stars in sparse cells (colour-bin median used): %d" % (
    len(uc), PAR["cell_min"], (cnt >= PAR["cell_min"]).sum(), (~np.isfinite(medc[inv])).sum()))
out("  u percentiles:", pct(u), "| median e_P/P %.4f -> unison window rule 3x = %.4f dex" % (
    np.nanmedian(eP), 3 * np.nanmedian(eP) / math.log(10)))

# ---------- geometry ----------
lr, br = np.radians(G["l"]), np.radians(G["b"])
unit = np.c_[np.cos(br) * np.cos(lr), np.cos(br) * np.sin(lr), np.sin(br)]
xyz = G["d"][:, None] * unit
tree_all = cKDTree(xyz)
cnt_iso = tree_all.query_ball_point(xyz, PAR["iso_radius"], workers=8, return_length=True) - 1
iso = cnt_iso < PAR["iso_min_neighbours"]
out("ISOLATION: R = %g ly, need >= %d others: isolated %d (%.1f%%)" % (PAR["iso_radius"], PAR["iso_min_neighbours"], iso.sum(), 100 * iso.mean()))
for lo, hi in [(0, 200), (200, 400), (400, 700), (700, 1000), (1000, 1305)]:
    mm = (G["d"] >= lo) & (G["d"] < hi)
    if mm.any():
        out("     %4d-%4d ly: n %7d median neighbours %3d isolated %5.1f%%" % (lo, hi, mm.sum(), np.median(cnt_iso[mm]), 100 * iso[mm].mean()))
live = np.where(~iso)[0]                       # group centres and members
tree = cKDTree(xyz[live])
dd, ii = tree.query(xyz[live], k=64, workers=8)
ok_rows = np.isfinite(dd[:, -1])
idx = live[np.minimum(ii, len(live) - 1)].astype(np.int32)          # (ng, 64) star indices into the sample
ng = len(live)
r_k = {k: dd[:, k - 1] for k in KS}
# each star's own radius for the control rules: the k = 64 radius of its own group (isolated stars: their 64th neighbour)
dd_all, _ = tree_all.query(xyz, k=64, workers=8)
r_star = dd_all[:, -1]

# ---------- kinematics ----------
vt = 4.74047 * np.c_[G["pmra"], G["pmdec"]] / G["plx"][:, None]
ra, de = np.radians(G["ra"]), np.radians(G["dec"])
pv = 4.74047 / G["plx"]
ph = np.c_[-np.sin(ra), np.cos(ra), np.zeros(n)]
qh = np.c_[-np.cos(ra) * np.sin(de), -np.sin(ra) * np.sin(de), np.cos(de)]
rh = np.c_[np.cos(ra) * np.cos(de), np.sin(ra) * np.cos(de), np.sin(de)]
AG = np.array([[-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
               [0.4941094278755837, -0.4448296299600112, 0.7469822444972189],
               [-0.8676661490190047, -0.1980763734312015, 0.4559837761750669]])
vsun = np.array(PAR["v_sun"]); R0 = PAR["r0_kpc"] * 3261.56; VC = PAR["v_c"]
vhel = (pv * G["pmra"])[:, None] * ph + (pv * G["pmdec"])[:, None] * qh + np.where(np.isfinite(G["rv"]), G["rv"], np.nan)[:, None] * rh
vg = vhel @ AG.T + vsun
X = xyz[:, 0] - R0; Y = xyz[:, 1]
Rcyl = np.hypot(X, Y)
Lz = X * vg[:, 1] - Y * vg[:, 0]
Rg = np.abs(Lz) / VC
vR = (X * vg[:, 0] + Y * vg[:, 1]) / Rcyl
vphi = np.abs(Lz) / Rcyl
epi = np.sqrt(vR ** 2 + 2 * (vphi - VC) ** 2)
vz = vg[:, 2]
# error of R_g: radial-velocity error projected on the direction of rotation, plus the distance error acting on the
# tangential velocity (proper-motion errors are negligible at these distances)
phi_hat = np.c_[-Y / Rcyl, X / Rcyl, np.zeros(n)] * np.sign(Lz)[:, None]
rh_g = rh @ AG.T
proj = np.abs(np.einsum("ij,ij->i", rh_g, phi_hat))
vt_phi = np.abs(np.einsum("ij,ij->i", (vhel - G["rv"][:, None] * rh) @ AG.T, phi_hat))
sRg = (Rcyl / VC) * np.sqrt((G["rve"] * proj) ** 2 + (vt_phi / poe[ids]) ** 2)
rg_ok = np.isfinite(Rg) & np.isfinite(sRg) & (sRg < PAR["rg_err_max"])
if not PAR.get("use_tape", True):
    rg_ok[:] = False            # pass A: no D2 radial-velocity errors, so no guiding-radius statistics
out("GUIDING RADIUS: with radial velocity %d; with error known %d; sigma(R_g) percentiles (ly) %s; usable (< %g ly): %d" % (
    np.isfinite(Rg).sum(), np.isfinite(sRg).sum(), pct(sRg, (10, 50, 90)), PAR["rg_err_max"], rg_ok.sum()))
out("   R_g - R0 of usable stars (ly):", pct((Rg - R0)[rg_ok]))

# ---------- D3 cluster membership ----------
inclu = np.zeros(n, bool); cl_name = np.full(n, "", dtype="U24")
d3 = os.path.join(D19, "d3", "d3_members.npz")
if os.path.exists(d3):
    M = np.load(d3, allow_pickle=False)
    # positional match at the catalogue epoch of each list (proper-motion corrected), 1 arcsec
    for key in M["lists"]:
        key = str(key)
        mra, mde, mep, mname = M[key + "_ra"], M[key + "_dec"], float(M[key + "_epoch"]), M[key + "_name"]
        dt = mep - PAR["dr4_epoch"]
        ra_e = G["ra"] + dt * G["pmra"] / 3.6e6 / np.cos(de)
        de_e = G["dec"] + dt * G["pmdec"] / 3.6e6
        a1, d1 = np.radians(ra_e), np.radians(de_e)
        t = cKDTree(np.c_[np.cos(d1) * np.cos(a1), np.cos(d1) * np.sin(a1), np.sin(d1)])
        a2, d2r = np.radians(mra), np.radians(mde)
        dist, j = t.query(np.c_[np.cos(d2r) * np.cos(a2), np.cos(d2r) * np.sin(a2), np.sin(d2r)], workers=8)
        okm = dist < np.radians(1.0 / 3600.0)
        new = np.zeros(n, bool); new[j[okm]] = True
        cl_name[j[okm]] = np.array([str(x)[:24] for x in mname[okm]])
        out("D3 list %s: %d rows, matched to sample stars within 1 arcsec: %d" % (key, len(mra), new.sum()))
        inclu |= new
else:
    out("NOTE: D3 membership file absent (development mode)")
out("sample stars in a catalogued cluster / group / string: %d (%.1f%%)" % (inclu.sum(), 100 * inclu.mean()))

# ---------- control pools ----------
# N2: same class cell and quality class, ecliptic latitude within n2_dlat deg, more than 3 r_star away (checked at draw)
key2 = cell.astype(np.int64) * 10 + G["qual"]
o2 = np.lexsort((G["elat"], key2))
rank2 = np.empty(n, np.int64); rank2[o2] = np.arange(n)
k2s, e2s = key2[o2], G["elat"][o2]
lo2 = np.empty(n, np.int64); hi2 = np.empty(n, np.int64)
st = 0
while st < n:
    en = st
    while en < n and k2s[en] == k2s[st]:
        en += 1
    e = e2s[st:en]
    pos = np.arange(en - st)
    # window: +-n2_dlat deg of ecliptic latitude, widened where needed to hold n2_window_min stars of the same cell
    half = PAR["n2_window_min"] // 2
    lo2[st:en] = st + np.clip(np.minimum(np.searchsorted(e, e - PAR["n2_dlat"], "left"), pos - half), 0, None)
    hi2[st:en] = st + np.clip(np.maximum(np.searchsorted(e, e + PAR["n2_dlat"], "right"), pos + half + 1), None, en - st)
    st = en
n2_lo = lo2[rank2]; n2_hi = hi2[rank2]
n2_size = n2_hi - n2_lo - 1
out("N2 POOL size percentiles:", pct(n2_size), "| stars with < %d: %d (%.2f%%)" % (PAR["pool_min"], (n2_size < PAR["pool_min"]).sum(), 100 * np.mean(n2_size < PAR["pool_min"])))
# N1: line-of-sight controls
tu = cKDTree(unit)
theta = np.minimum(np.radians(PAR["n1_cone_max_deg"]), np.maximum(np.radians(PAR["n1_cone_min_deg"]), PAR["n1_cone_mult"] * r_star / G["d"]))
chord = 2 * np.sin(theta / 2)
indptr = np.zeros(n + 1, np.int64); chunks = []
B = 20000
for s0 in range(0, n, B):
    s1 = min(n, s0 + B)
    lists = tu.query_ball_point(unit[s0:s1], chord[s0:s1], workers=8)
    for i, lst in enumerate(lists):
        ig = s0 + i
        j = np.asarray(lst, dtype=np.int64)
        dz = np.abs(G["d"][j] - G["d"][ig])
        k = j[(dz > 3 * r_star[ig]) & (dz < PAR["n1_depth_frac"] * G["d"][ig]) & (np.abs(G["bprp"][j] - G["bprp"][ig]) < PAR["n1_dbprp"])
              & (np.abs(G["MG"][j] - G["MG"][ig]) < PAR["n1_dmg"]) & (np.abs(G["g"][j] - G["g"][ig]) < PAR["n1_dg"]) & (j != ig)
              & (np.abs(G["ntr"][j] / G["ntr"][ig] - 1) < PAR["n1_dtransits"]) & ((G["qual"][j] & 1) == (G["qual"][ig] & 1))]
        chunks.append(k.astype(np.int32))
        indptr[ig + 1] = indptr[ig] + len(k)
n1_ind = np.concatenate(chunks) if chunks else np.zeros(0, np.int32)
n1_size = np.diff(indptr)
out("N1 POOL (cone = max(%g deg, %g x r/d), cap %g deg) size percentiles: %s | stars with >= %d: %d (%.1f%%)" % (
    PAR["n1_cone_min_deg"], PAR["n1_cone_mult"], PAR["n1_cone_max_deg"], pct(n1_size), PAR["pool_min"],
    (n1_size >= PAR["pool_min"]).sum(), 100 * np.mean(n1_size >= PAR["pool_min"])))
for lo, hi in [(0, 200), (200, 400), (400, 700), (700, 1000), (1000, 1305)]:
    mm = (G["d"] >= lo) & (G["d"] < hi)
    if mm.any():
        out("     %4d-%4d ly: median N1 pool %4d; with >= %d: %5.1f%%" % (lo, hi, np.median(n1_size[mm]), PAR["pool_min"], 100 * np.mean(n1_size[mm] >= PAR["pool_min"])))

# ---------- stability percentile (T2): rank of s within the star's N2 pool (one-star quantity) ----------
vstab = np.full(n, np.nan)
if True:
    ss = sstab[o2]
    st = 0
    # percentile of s among the stars of the same cell and quality class within the latitude window
    order_s = np.empty(n)
    # computed blockwise per key group to stay vectorised
    st = 0
    while st < n:
        en = st
        while en < n and k2s[en] == k2s[st]:
            en += 1
        seg = ss[st:en]
        m = en - st
        if m >= PAR["pool_min"]:
            l0 = lo2[st:en] - st; h0 = hi2[st:en] - st
            if m <= 4000:
                less = (seg[None, :] < seg[:, None])
                eq = (seg[None, :] == seg[:, None])
                win = (np.arange(m)[None, :] >= l0[:, None]) & (np.arange(m)[None, :] < h0[:, None])
                cntw = win.sum(axis=1) - 1
                vv = ((less & win).sum(axis=1) + 0.5 * ((eq & win).sum(axis=1) - 1)) / np.maximum(cntw, 1)
            else:
                vv = np.empty(m)
                for a0 in range(0, m, 2000):
                    a1 = min(m, a0 + 2000)
                    less = (seg[None, :] < seg[a0:a1, None]); eq = (seg[None, :] == seg[a0:a1, None])
                    win = (np.arange(m)[None, :] >= l0[a0:a1, None]) & (np.arange(m)[None, :] < h0[a0:a1, None])
                    cntw = win.sum(axis=1) - 1
                    vv[a0:a1] = ((less & win).sum(axis=1) + 0.5 * ((eq & win).sum(axis=1) - 1)) / np.maximum(cntw, 1)
            order_s[st:en] = vv
        else:
            order_s[st:en] = np.nan
        st = en
    vstab = order_s[rank2]
    vstab[~np.isfinite(sstab)] = np.nan          # single-sector stars carry no stability value
    out("T2 stability percentile v (0 = most stable in its pool): percentiles", pct(vstab), "| mean %.4f" % np.nanmean(vstab))

# ---------- groups: eligibility, strata, orders ----------
gc = np.array([R0, 0.0, 0.0])
res = {}
strat_names = {0: "X (not eligible)", 1: "N1", 2: "N2", 3: "C", 4: "K (Kepler field)"}
for k in KS:
    mem = idx[:, :k]
    r = r_k[k]
    elig = ok_rows & (r <= PAR["r_max"]) & (G["los"][mem].max(axis=1) <= r / 3.0)
    v = vt[mem]
    sig = np.sqrt(((v - v.mean(axis=1, keepdims=True)) ** 2).sum(axis=2).mean(axis=1) / 2.0)
    fcl = inclu[mem].mean(axis=1)
    fkep = kep[mem].mean(axis=1)
    isC = (fcl > 0.25) | (sig < PAR["comoving_kms"])
    # a member without enough controls keeps its own value in every null realisation; at most k/8 such members
    n1ok = (n1_size[mem] < PAR["pool_min"]).sum(axis=1) <= k // 8
    n2ok = (n2_size[mem] < PAR["pool_min"]).sum(axis=1) <= k // 8
    strat = np.zeros(ng, np.int8)
    strat[elig & n2ok] = 2
    strat[elig & n1ok] = 1
    strat[elig & isC] = 3
    strat[elig & (fkep > 0.25)] = 4
    out("GROUPS k=%d: centres %d | radius percentiles (ly) %s | eligible geometry %d | strata: %s" % (
        k, ng, pct(r, (5, 25, 50, 75, 95)), elig.sum(), {strat_names[s]: int((strat == s).sum()) for s in range(5)}))
    out("     lost only to a member without N2 controls: %d | co-moving (< %g km/s): %d | > 25%% catalogued members: %d" % (
        (elig & ~n2ok & ~isC).sum(), PAR["comoving_kms"], (elig & (sig < PAR["comoving_kms"])).sum(), (elig & (fcl > 0.25)).sum()))
    for lo, hi in [(0, 200), (200, 400), (400, 700), (700, 1000), (1000, 1305)]:
        mm = (G["d"][live] >= lo) & (G["d"][live] < hi)
        if mm.any():
            out("        %4d-%4d ly: centres %7d eligible %7d N1 %7d N2 %7d C %6d median radius %5.1f" % (
                lo, hi, mm.sum(), (elig & mm).sum(), ((strat == 1) & mm).sum(), ((strat == 2) & mm).sum(), ((strat == 3) & mm).sum(), np.median(r[mm])))
    # order (a): coordinate along the line from the group centre to the Galactic centre, nearest the centre first
    ctr = xyz[mem[:, 0]]
    axis = gc[None, :] - ctr; axis /= np.linalg.norm(axis, axis=1)[:, None]
    coord = np.einsum("nkj,nj->nk", xyz[mem], axis)
    oa = np.take_along_axis(mem, np.argsort(-coord, axis=1, kind="stable"), axis=1)
    spacing = (coord.max(axis=1) - coord.min(axis=1)) / (k - 1.0)
    perr = G["los"][mem] * np.abs(np.einsum("nkj,nj->nk", unit[mem], axis))
    ok_a = (np.median(perr, axis=1) / spacing) < PAR["order_err_frac"]
    # order (b): guiding radius, usable members only, padded with -1
    rgm = np.where(rg_ok[mem], Rg[mem], np.inf)
    ob_arg = np.argsort(rgm, axis=1, kind="stable")
    ob = np.take_along_axis(mem, ob_arg, axis=1)
    nb = rg_ok[mem].sum(axis=1)
    ob[np.arange(k)[None, :] >= nb[:, None]] = -1
    ok_b = nb >= PAR["order_b_min"]
    out("     order (a) readable: %d of eligible %d (%.1f%%) | order (b) with >= %d usable guiding radii: %d (%.1f%%)" % (
        (ok_a & elig).sum(), elig.sum(), 100 * (ok_a & elig).sum() / max(elig.sum(), 1), PAR["order_b_min"],
        (ok_b & elig).sum(), 100 * (ok_b & elig).sum() / max(elig.sum(), 1)))
    # non-overlapping greedy set, in source_id order of the centre, per stratum
    nonov = np.zeros(ng, bool)
    order_c = np.argsort(G["sid"][mem[:, 0]], kind="stable")
    for s in (1, 2, 3):
        used = np.zeros(n, bool)
        for gi in order_c:
            if strat[gi] == s and not used[mem[gi]].any():
                nonov[gi] = True
                used[mem[gi]] = True
    out("     non-overlapping groups: N1 %d N2 %d C %d" % tuple(int((nonov & (strat == s)).sum()) for s in (1, 2, 3)))
    res["strat%d" % k] = strat; res["oa%d" % k] = oa.astype(np.int32); res["ob%d" % k] = ob.astype(np.int32)
    res["oka%d" % k] = ok_a; res["okb%d" % k] = ok_b; res["nonov%d" % k] = nonov; res["r%d" % k] = r.astype("f4")
    res["sig%d" % k] = sig.astype("f4"); res["fcl%d" % k] = fcl.astype("f4")

if PAR.get("unison_w") == "rule":
    PAR["unison_w"] = round(float(3 * np.nanmedian(eP) / math.log(10)), 4)
    out("UNISON WINDOW by rule (3 x median e_P/P): %.4f dex" % PAR["unison_w"])
b_star = math.log2(math.log(PAR["p_max"] / PAR["p_min"]) / (4 * np.nanmedian(eP)))
n_grp = sum(int((res["strat%d" % k] > 0).sum()) for k in KS)
out("CAPACITY: median e_P/P %.4f -> b* = %.2f bits; channel factor %.2f -> %.2f usable bits per star" % (
    np.nanmedian(eP), b_star, PAR["channel"], PAR["channel"] * b_star))
np.savez(os.path.join(OUT, "prep.npz"), sid=G["sid"], P=G["P"], u=u, eP=eP, spike=spike, vstab=vstab, qual=G["qual"], band=band,
         xyz=xyz.astype("f4"), d=G["d"].astype("f4"), l=G["l"], b=G["b"], elat=G["elat"], bprp=G["bprp"], MG=G["MG"], g=G["g"],
         los=G["los"].astype("f4"), Rg=Rg, sRg=sRg, rg_ok=rg_ok, vz=vz, epi=epi, inclu=inclu, cl_name=cl_name, kep=kep,
         r_star=r_star.astype("f4"), idx=idx, live=live.astype(np.int32), n2_order=o2.astype(np.int32),
         n2_lo=n2_lo.astype(np.int32), n2_hi=n2_hi.astype(np.int32), n1_indptr=indptr, n1_ind=n1_ind,
         spike_bins=wide, spike_edges=edges, cell=cell.astype(np.int32), **res)
PAR["b_star"] = round(float(b_star), 3)
json.dump(PAR, open(os.path.join(OUT, "params.json"), "w"), indent=1, sort_keys=True)
open(os.path.join(OUT, "PREP_REPORT.txt"), "w").write("\n".join(LOG) + "\n")
out("PREP DONE")
