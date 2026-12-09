# JWST time-series observations (MAST listing) against the D18-D20 sample stars. Usage: xmatch.py jwst_ts.json
import sys, os, json, numpy as np, collections
from scipy.spatial import cKDTree
H = os.path.expanduser
J = [x for x in json.load(open(sys.argv[1])) if x["s_ra"] is not None and x["s_dec"] is not None]
print("JWST time-series entries with coordinates:", len(J), "| distinct targets", len(set(x["target_name"] for x in J)))
C = np.load(H("~/d18/census/c0_stars.npz")); csid = C["sid"]; o = np.argsort(csid)
def unit(ra, dec):
    ra = np.radians(ra); dec = np.radians(dec); return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]
S = {}
for lab, p in (("D18 pass A", "~/d18/prep/A/prep.npz"), ("D18 pass B (primary)", "~/d18/prep/B/prep.npz"), ("D18 pass GS", "~/d18/prep/GS/prep.npz"), ("D20 pass K (primary)", "~/d20/geom/K/prep.npz"),
               ("D19 pass T (primary)", "~/d19/prep/T/prep.npz"), ("D19 pass T1", "~/d19/prep/T1/prep.npz")):
    if os.path.exists(H(p)): S[lab] = np.load(H(p), allow_pickle=True)["sid"]
S["all Gaia DR4 stars with a period in the D18 download"] = csid
# D19 coordinates: TARS table for stars not in the Gaia census
tra = {}
try:
    import pyarrow.feather as pf
    T = pf.read_table(H("~/d19/ext/tars_table_2.feather"), columns=["dr3_source_id", "ra", "dec", "pmra", "pmdec"]); tra = {k: np.asarray(T.column(k).to_numpy(zero_copy_only=False)) for k in T.column_names}
    to = np.argsort(tra["dr3_source_id"])
except Exception as e:
    print("TARS table not readable:", e)
jt = np.array([x["t_min"] or 60000.0 for x in J]); jyr = 2000.0 + (jt - 51544.5) / 365.25; ju = unit(np.array([x["s_ra"] for x in J]), np.array([x["s_dec"] for x in J])); tree = cKDTree(ju)
def coords(sid):
    j = np.searchsorted(csid[o], sid); j[j >= len(o)] = 0; inc = csid[o][j] == sid; ci = o[j]
    ra = np.where(inc, C["ra"][ci], np.nan); dec = np.where(inc, C["dec"][ci], np.nan); pmr = np.where(inc, C["pmra"][ci], 0.0); pmd = np.where(inc, C["pmdec"][ci], 0.0)
    if tra and (~inc).any():
        k = np.searchsorted(tra["dr3_source_id"][to], sid[~inc]); k[k >= len(to)] = 0; ti = to[k]; ok = tra["dr3_source_id"][ti] == sid[~inc]
        for arr, key in ((ra, "ra"), (dec, "dec"), (pmr, "pmra"), (pmd, "pmdec")):
            v = arr[~inc]; v[ok] = tra[key][ti][ok]; arr[~inc] = v
    return ra, dec, np.nan_to_num(pmr), np.nan_to_num(pmd)
for lab, sid in S.items():
    ra, dec, pmr, pmd = coords(sid.astype(np.int64)); good = np.isfinite(ra)
    # positions moved from Gaia epoch 2016.0 to 2024.5 (middle of the JWST mission so far); refined per match below
    dt = 8.5; ra2 = ra + pmr * dt / 3.6e6 / np.cos(np.radians(dec)); dec2 = dec + pmd * dt / 3.6e6
    u = unit(ra2[good], dec2[good]); gi = np.where(good)[0]; hits = []
    for rad_as in (60.0,):
        pairs = cKDTree(u).query_ball_tree(tree, 2 * np.sin(np.radians(rad_as / 3600.0) / 2))
        for a, pl in enumerate(pairs):
            for b in pl:
                i = gi[a]; d = jyr[b] - 2016.0; r = ra[i] + pmr[i] * d / 3.6e6 / np.cos(np.radians(dec[i])); de = dec[i] + pmd[i] * d / 3.6e6
                sep = np.degrees(np.arccos(np.clip((unit(np.array([r]), np.array([de])) @ ju[b])[0], -1, 1))) * 3600; hits.append((i, b, sep))
    near = [(i, b, s) for i, b, s in hits if s < 5.0]; st = sorted(set(int(sid[i]) for i, b, s in near)); fld = sorted(set(int(sid[i]) for i, b, s in hits))
    print("\n%s: %d stars (%d with coordinates) | stars that ARE a JWST time-series target (within 5 arcsec): %d | stars within 60 arcsec of one: %d" % (lab, len(sid), good.sum(), len(st), len(fld)))
    if lab.startswith("all Gaia"):
        per = collections.defaultdict(list)
        for i, b, s in near: per[int(sid[i])].append((b, s))
        ALLT = {}
        for s_, lst in sorted(per.items(), key=lambda t: J[t[1][0][0]]["target_name"] or ""):
            i = np.where(sid == s_)[0][0]; ci = o[np.searchsorted(csid[o], s_)]; x = [J[b] for b, _ in lst]
            ins = collections.Counter(y["instrument_name"] for y in x); hrs = sum((y["t_exptime"] or 0) for y in x) / 3600.0
            memb = [l2 for l2, s2 in S.items() if not l2.startswith("all") and s_ in set(s2.tolist())]
            print("   %-22s Gaia %d  G %.1f  period %.2f d  dist %.0f ly | entries %d, %.1f h, %s | programmes %s | public %d of %d | in: %s" % ((x[0]["target_name"] or "")[:22], s_, C["g"][ci], C["P"][ci], 3261.6 / C["plx"][ci],
                  len(x), hrs, dict(ins), sorted(set(y["proposal_id"] for y in x))[:6], sum(y["dataRights"] == "PUBLIC" for y in x), len(x), ", ".join(memb) or "no sample (period only)"))
