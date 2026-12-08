#!/usr/bin/env python3
"""D20 one-star quantities (no statistic combining stars). For every star of the D18 pass A/B samples: the chromatic
index c = slope of the (BP - RP) magnitude variation on the simultaneous G variation over its Gaia DR4 transits, with the
estimator of the feasibility pass (d20_feas.py), unchanged: transits with positive G, BP and RP flux; 5-MAD clip in each
band; at least 30 clean transits; ordinary least squares; slope and error divided by the attenuation factor
max(1 - median reported G error^2 / variance of G, 0.05).
Usage: d20_star.py <parts_dir> <out.npz> [partial]   ('partial' allows an incomplete download: tests only)"""
import nopandas, sys, os, glob, numpy as np, pyarrow as pa, pyarrow.parquet as pq
H = os.path.expanduser("~/d20/"); PARTS = os.path.expanduser(sys.argv[1]); OUT = os.path.expanduser(sys.argv[2])
files = sorted(glob.glob(os.path.join(PARTS, "*.parquet"))); nexp = sum(1 for _ in open(H + "ext/_data_file_sizes.txt"))
print("parts", len(files), "of", nexp, flush=True)
if len(files) != nexp and "partial" not in sys.argv:
    sys.exit("download incomplete")
COLS = ["source_id", "g_obs_time", "g_flux", "g_flux_error", "bp_flux", "bp_flux_error", "rp_flux", "rp_flux_error"]
A = {c: [] for c in COLS}
for f in files:
    t = pq.read_table(f, columns=COLS)
    if t.num_rows:
        for c in COLS:
            A[c].append(t[c].to_numpy(zero_copy_only=False))
A = {c: np.concatenate(v) for c, v in A.items()}
sid = A["source_id"].astype(np.int64)
with np.errstate(all="ignore"):
    mag = {b: -2.5 * np.log10(np.where(A[b + "_flux"] > 0, A[b + "_flux"], np.nan)) for b in ("g", "bp", "rp")}
    err = {b: 1.0857 * A[b + "_flux_error"] / A[b + "_flux"] for b in ("g", "bp", "rp")}
order = np.lexsort((A["g_obs_time"], sid)); st = sid[order]; cut = np.r_[0, np.where(np.diff(st))[0] + 1, len(st)]
print("transits", len(sid), "| stars", len(cut) - 1, flush=True)


def slope(x, y):
    x = x - x.mean(); y = y - y.mean(); sxx = (x * x).sum(); s = (x * y).sum() / sxx; r = y - s * x
    return s, np.sqrt((r * r).sum() / (len(x) - 2) / sxx), r.std()


K = ["ntot", "n", "sg", "sb", "sr", "eg", "eb", "er", "sB", "eB", "sR", "eR", "c", "ec", "c1", "c2", "att"]
R = np.full((len(cut) - 1, len(K)), np.nan); S = np.zeros(len(cut) - 1, np.int64)
for i, (a, b) in enumerate(zip(cut[:-1], cut[1:])):
    ix = order[a:b]; g, bp, rp = mag["g"][ix], mag["bp"][ix], mag["rp"][ix]; S[i] = st[a]
    ok = np.isfinite(g) & np.isfinite(bp) & np.isfinite(rp)
    with np.errstate(all="ignore"):
        for v in (g, bp, rp):
            med = np.nanmedian(v); md = 1.4826 * np.nanmedian(np.abs(v - med)); ok &= np.abs(v - med) < 5 * max(md, 1e-4)
    n = int(ok.sum()); R[i, 0] = b - a; R[i, 1] = n
    if n < 30:
        continue
    g, bp, rp = g[ok], bp[ok], rp[ok]; eg = np.median(err["g"][ix][ok]); eb = np.median(err["bp"][ix][ok]); er = np.median(err["rp"][ix][ok])
    vg = g.var(ddof=1)
    if not vg > 0:
        continue
    att = max(1 - eg ** 2 / vg, 0.05)
    sB, eB, _ = slope(g, bp); sR, eR, _ = slope(g, rp); c, ec, _ = slope(g, bp - rp)
    h = np.arange(n) % 2 == 0; c1 = slope(g[h], (bp - rp)[h])[0]; c2 = slope(g[~h], (bp - rp)[~h])[0]
    R[i, 2:] = [g.std(ddof=1), bp.std(ddof=1), rp.std(ddof=1), eg, eb, er, sB / att, eB / att, sR / att, eR / att, c / att, ec / att, c1 / att, c2 / att, att]
np.savez(OUT, sid=S, **{k: R[:, j] for j, k in enumerate(K)})
print("STAR TABLE DONE stars", len(S), "| with a chromatic index", int(np.isfinite(R[:, K.index("c")]).sum()), flush=True)
