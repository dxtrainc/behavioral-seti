# D20 FEASIBILITY: colour of the rotational signal in Gaia DR4 epoch photometry. ONE-STAR quantities only (no statistic
# combining the stars of a spatial group). For each D18 pass-B gold star: slopes of the BP and RP variations on the
# simultaneous G variation (same transit), s_B and s_R, and the chromatic index c = s_B - s_R = d(BP-RP)/dG.
# Spots: fainter = redder, s_B > 1 > s_R, c > 0. A grey (achromatic) modulation: s_B = s_R = 1, c = 0.
import nopandas, sys, os, numpy as np, pyarrow.parquet as pq
H = os.path.expanduser("~/d20/"); out = open(H + "FEASIBILITY.txt", "w")
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.write(s + "\n")
pc5 = lambda a: np.round(np.nanpercentile(a, [5, 25, 50, 75, 95]), 4).tolist()
T = pq.read_table(H + "epochs_gold.parquet"); A = {n: T[n].to_numpy(zero_copy_only=False) for n in T.column_names if not n.startswith("transit_")}
p = np.load(os.path.expanduser("~/d18/prep/B/prep.npz"), allow_pickle=True)
o = np.argsort(p["sid"]); j = np.searchsorted(p["sid"][o], A["source_id"]); pi = o[j]; assert (p["sid"][pi] == A["source_id"]).all()
mag = {b: -2.5 * np.log10(np.where(A[b + "_flux"] > 0, A[b + "_flux"], np.nan)) for b in ("g", "bp", "rp")}
err = {b: 1.0857 * A[b + "_flux_error"] / A[b + "_flux"] for b in ("g", "bp", "rp")}
P("D20 FEASIBILITY (one-star quantities only) | transits", len(pi), "| stars", len(np.unique(pi)))
order = np.lexsort((A["g_obs_time"], pi)); st = pi[order]; cut = np.r_[0, np.where(np.diff(st))[0] + 1, len(st)]
R = []
def slope(x, y, w=None):
    x = x - x.mean(); y = y - y.mean(); sxx = (x * x).sum(); s = (x * y).sum() / sxx; r = y - s * x
    return s, np.sqrt((r * r).sum() / (len(x) - 2) / sxx), r.std()
for a, b in zip(cut[:-1], cut[1:]):
    ix = order[a:b]; g, bp, rp = mag["g"][ix], mag["bp"][ix], mag["rp"][ix]
    ok = np.isfinite(g) & np.isfinite(bp) & np.isfinite(rp)
    for v in (g, bp, rp):
        med = np.nanmedian(v); md = 1.4826 * np.nanmedian(np.abs(v - med)); ok &= np.abs(v - med) < 5 * max(md, 1e-4)
    n = ok.sum(); ntot = b - a
    if n < 30:
        R.append([st[a], ntot, n] + [np.nan] * 17); continue
    g, bp, rp = g[ok], bp[ok], rp[ok]; eg = np.median(err["g"][ix][ok]); eb = np.median(err["bp"][ix][ok]); er = np.median(err["rp"][ix][ok])
    vg = g.var(ddof=1); att = max(1 - eg ** 2 / vg, 0.05)            # attenuation of an OLS slope by the G noise (reported errors)
    sB, eB, rB = slope(g, bp); sR, eR, rR = slope(g, rp); c, ec, rc = slope(g, bp - rp)
    h = np.arange(n) % 2 == 0; c1 = slope(g[h], (bp - rp)[h])[0]; c2 = slope(g[~h], (bp - rp)[~h])[0]
    R.append([st[a], ntot, n, g.std(ddof=1), bp.std(ddof=1), rp.std(ddof=1), eg, eb, er, sB / att, eB / att, sR / att, eR / att, c / att, ec / att,
              c1 / att, c2 / att, rB / eb, rR / er, att])
R = np.array(R); si = R[:, 0].astype(int); K = ["i", "ntot", "n", "sg", "sb", "sr", "eg", "eb", "er", "sB", "eB", "sR", "eR", "c", "ec", "c1", "c2", "rnB", "rnR", "att"]
D = {k: R[:, i] for i, k in enumerate(K)}; D["G"] = p["g"][si]; D["col"] = p["bprp"][si]; D["Prot"] = p["P"][si]; D["sid"] = p["sid"][si]; D["d"] = p["d"][si]
np.savez(H + "feas_stars.npz", **D)
ok = np.isfinite(D["c"]); P("stars with >= 30 clean simultaneous G/BP/RP transits:", int(ok.sum()), "of", len(ok))
P("transits per star (all / clean simultaneous) 5,25,50,75,95%:", pc5(D["ntot"]), "/", pc5(D["n"][ok]))
P("G magnitude:", pc5(D["G"][ok]), "| BP-RP:", pc5(D["col"][ok]), "| rotation period d:", pc5(D["Prot"][ok]))
P("scatter over transits (mag): G", pc5(D["sg"][ok]), "| BP", pc5(D["sb"][ok]), "| RP", pc5(D["sr"][ok]))
P("median reported error per transit (mag): G", pc5(D["eg"][ok]), "| BP", pc5(D["eb"][ok]), "| RP", pc5(D["er"][ok]))
P("G signal-to-noise of the variability (scatter / error):", pc5((D["sg"] / D["eg"])[ok]), "| attenuation factor used:", pc5(D["att"][ok]))
P("residual scatter about the fit / reported error (1 = errors right): BP", pc5(D["rnB"][ok]), "| RP", pc5(D["rnR"][ok]))
P("")
P("SLOPES ON G (spots: s_B > 1 > s_R, c > 0; grey: 1, 1, 0)")
P("  s_B:", pc5(D["sB"][ok]), "| s_R:", pc5(D["sR"][ok]), "| c = s_B - s_R:", pc5(D["c"][ok]))
P("  per-star standard error of c:", pc5(D["ec"][ok]))
z = (D["c"] / D["ec"])[ok]; P("  c / its error:", pc5(z), "| stars with c > 0 by > 3 sigma: %.1f%% | by > 2 sigma: %.1f%% | c < 0 by > 3 sigma: %.1f%%" % (100 * (z > 3).mean(), 100 * (z > 2).mean(), 100 * (z < -3).mean()))
d = (D["c1"] - D["c2"])[ok]; hs = 1.4826 * np.median(np.abs(d - np.median(d))) / 2   # error of the full-sample c implied by the halves
rk = lambda v: np.argsort(np.argsort(v))
P("  split halves (alternate transits): Spearman correlation of c1 and c2 %.3f | error of c implied by the halves %.4f (median formal %.4f)" % (
    np.corrcoef(rk(D["c1"][ok]), rk(D["c2"][ok]))[0, 1], hs, np.median(D["ec"][ok])))
P("")
def table(name, v, edges):
    P("BY " + name + ": bin, stars, median s_B, s_R, c, robust scatter of c, median error of c, intrinsic scatter, % with c > 3 sigma")
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = ok & (v >= lo) & (v < hi)
        if m.sum() < 40: continue
        c = D["c"][m]; sc = 1.4826 * np.median(np.abs(c - np.median(c))); me = np.median(D["ec"][m])
        P("  %7.3f-%7.3f %5d  %.3f  %.3f  %.3f  %.3f  %.3f  %.3f  %4.1f" % (lo, hi, m.sum(), np.median(D["sB"][m]), np.median(D["sR"][m]), np.median(c), sc, me,
                                                                    np.sqrt(max(sc ** 2 - me ** 2, 0)), 100 * ((c / D["ec"][m]) > 3).mean()))
table("G MAGNITUDE", D["G"], [9, 12, 13, 14, 15, 16, 17, 19])
table("BP-RP COLOUR", D["col"], [0.6, 0.9, 1.2, 1.5, 1.8, 2.2, 2.6, 3.2])
table("G SCATTER (mag)", D["sg"], [0, 0.005, 0.01, 0.02, 0.03, 0.05, 0.1, 1])
table("ROTATION PERIOD (d)", D["Prot"], [1, 2, 4, 8, 16, 45.01])
table("DISTANCE (ly)", D["d"], [0, 300, 500, 700, 1000, 1305])
P("")
# class residual of c (median by colour bin of 0.1 mag removed) and the projected group test (ANALYTIC, no real groups)
cb = np.floor(D["col"] / 0.1).astype(int); cres = np.full(len(ok), np.nan); cmed = np.full(len(ok), np.nan)
for b in np.unique(cb[ok]):
    m = ok & (cb == b)
    if m.sum() >= 20: cmed[m] = np.median(D["c"][m]); cres[m] = D["c"][m] - cmed[m]
m = np.isfinite(cres); stot = 1.4826 * np.median(np.abs(cres[m])); sd = np.std(cres[m]); cbar = np.median(cmed[m])
P("CLASS RESIDUAL OF c (colour-bin median removed): stars %d | robust scatter %.3f | plain sd %.3f | typical class median c %.3f" % (m.sum(), stot, sd, cbar))
P("  fraction beyond 3 robust sigma: %.2f%% (Gaussian 0.27%%)" % (100 * (np.abs(cres[m]) > 3 * stot).mean()))
P("PROJECTED GROUP TEST (analytic): m of k members made grey (c = 0) shift the group mean of the class residual by (m/k) x class median;")
P("  z = (m/k) x cbar x sqrt(k) / scatter. Members needed for z = 6 (roughly the largest chance value among ~60,000 groups):")
for k in (16, 32, 64):
    need = 6 * stot * np.sqrt(k) / cbar; P("   k = %d: m >= %.1f %s" % (k, need, "(not reachable)" if need > k else ""))
P("  the same with the plain sd (outliers included): " + ", ".join("k=%d: %.1f" % (k, 6 * sd * np.sqrt(k) / cbar) for k in (16, 32, 64)))
out.close()
