# builds the D19 code from the sealed D18 code: same statistics, TESS (TARS) front end, seeds [19, ...]
import os
src = os.path.expanduser("~/d18/"); dst = os.path.expanduser("~/d19/")


def conv(s):
    return s.replace("d18_", "d19_").replace("D18", "D19").replace("[18, ", "[19, ")


for f in ("run", "balance", "gates", "report", "inject", "sec"):
    s = conv(open(src + "d18_%s.py" % f).read())
    if f == "run":
        s = s.replace("D19 scoring:", "D19 scoring (code of D18, seeds 19):")
    open(dst + "d19_%s.py" % f, "w").write(s)
p = open(src + "d18_prep.py").read()
a = p.index("Z = np.load(os.path.join(CEN, \"c0_stars.npz\"))"); b = p.index("# ---------- spike list")
front = r'''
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
# Gaia DR4 census (D18 download D1): real parallax errors where the star is in it, and the Gaia period for the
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
# scan-matched controls are also matched in brightness, hence roughly in distance: the D18 family-S lesson)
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

'''
p = p[:a] + front.lstrip("\n") + p[b:]
p = conv(p)
old = "if TAG == \"gold\":\n    ss = sstab[o2]"
assert old in p; p = p.replace(old, "if True:\n    ss = sstab[o2]")
old = "    vstab = order_s[rank2]\n"
assert old in p; p = p.replace(old, "    vstab = order_s[rank2]\n    vstab[~np.isfinite(sstab)] = np.nan          # single-sector stars carry no stability value\n")
p = p.replace("D19 preparation (clock-free).", "D19 preparation (clock-free; D18 code with a TESS/TARS front end).")
p = p.replace("Usage: d19_prep.py <params.json> <gold|gs> <census_dir> <out_dir>", "Usage: d19_prep.py <params.json> <tars|agree> <d18_census_dir> <out_dir>")
old = '(G["qual"][j] == G["qual"][ig])]'
assert old in p; p = p.replace(old, '((G["qual"][j] & 1) == (G["qual"][ig] & 1))]')   # N1: same multi-sector class; brightness is matched by n1_dg
open(dst + "d19_prep.py", "w").write(p)
print("written")
