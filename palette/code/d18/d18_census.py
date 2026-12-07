#!/usr/bin/env python3
"""D18 census C0 (clock-free). ONE-STAR distributions only, plus the kth-neighbour DISTANCE distribution (geometry
only; no period enters any neighbour computation). Never computes a group statistic of periods or phases.
Reads ~/d18/cat/c_*.csv.gz, writes ~/d18/census/C0_REPORT.txt, c0_hist.npz and the compact star table c0_stars.npz
(positions and one-star quantities, for the later registered code)."""
import os, glob, gzip, csv, sys, json, math
import numpy as np

CAT = os.path.expanduser("~/d18/cat")
OUT = os.path.expanduser("~/d18/census")
os.makedirs(OUT, exist_ok=True)
csv.field_size_limit(10 ** 9)
LY = 3.26156


def arr(s):
    s = s.strip().strip('"').strip("()")
    if not s:
        return np.zeros(0)
    return np.array([float(x) if x.strip() not in ("", "NaN", "null") else np.nan for x in s.split(",")])


def fl(x):
    try:
        return float(x)
    except Exception:
        return np.nan


files = sorted(glob.glob(os.path.join(CAT, "c_*.csv.gz")))
metas = sorted(glob.glob(os.path.join(CAT, "c_*.json")))
expect = sum(json.load(open(m))["count"] for m in metas)
cols = "sid ra dec l b elat plx plxe pmra pmdec rv g bprp ruwe nobs ntr P Pq fap nseg nval amp nvs nkeep s agree agree2 nag sag full".split()
D = {c: [] for c in cols}
nrow = 0
for f in files:
    with gzip.open(f, "rt", newline="") as fh:
        for r in csv.DictReader(fh):
            nrow += 1
            P = fl(r["best_rotation_period"])
            sp = arr(r["segments_rotation_period"]); t0 = arr(r["segments_start_time"]); t1 = arr(r["segments_end_time"])
            sn = arr(r["segments_g_sin_term"]); sf = arr(r["segments_rotation_period_fap"])
            n = min(len(sp), len(t0), len(t1), len(sn), len(sf))
            sp, t0, t1, sn, sf = sp[:n], t0[:n], t1[:n], sn[:n], sf[:n]
            # DR4 documentation: fit terms exist when segment FAP < 0.05; accepted segments have FAP <= 0.025
            fitted = np.isfinite(sn) & np.isfinite(sp) & (sp > 0)
            valid = np.isfinite(sf) & (sf <= 0.025) & np.isfinite(sp) & (sp > 0)
            # drop a valid segment that spans another valid segment (whole-span segments)
            keep = valid.copy()
            idx = np.where(valid)[0]
            for i in idx:
                for j in idx:
                    if i != j and t0[i] <= t0[j] + 1e-6 and t1[i] >= t1[j] - 1e-6 and (t1[i] - t0[i]) > (t1[j] - t0[j]) + 1e-6:
                        keep[i] = False
                        break
            pk = sp[keep]
            if len(pk) >= 2 and P > 0:
                s = 1.4826 * np.median(np.abs(pk - np.median(pk))) / P
            else:
                s = np.nan
            nv = fl(r["num_valid_segments"])
            # sub-segments (not the whole-series one) accepted AND within 20% of the best period (the DR4 grouping
            # tolerance; >= 2 of them = the DR4 paper's "gold" class, 1 = "silver")
            ag = (keep & (np.abs(sp / P - 1) < 0.20)) if P > 0 else np.zeros(n, bool)
            nag = int(ag.sum())
            sag = (np.std(sp[ag], ddof=1) / P / math.sqrt(nag)) if nag >= 2 else np.nan
            full = float(n > 0 and bool(valid[-1]) and P > 0 and abs(sp[-1] / P - 1) < 0.20)
            vals = [int(r["source_id"]), fl(r["ra"]), fl(r["dec"]), fl(r["l"]), fl(r["b"]), fl(r["ecl_lat"]),
                    fl(r["parallax"]), fl(r["parallax_error"]), fl(r["pmra"]), fl(r["pmdec"]), fl(r["radial_velocity"]),
                    fl(r["phot_g_mean_mag"]), fl(r["bp_rp"]), fl(r["ruwe"]), fl(r["phot_g_n_obs"]),
                    fl(r["astrometric_matched_transits"]), P, fl(r["best_rotation_period_error"]),
                    fl(r["best_rotation_period_fap"]), fl(r["num_segments"]), nv, fl(r["max_fit_amplitude"]),
                    int(valid.sum()), int(keep.sum()), s, float(valid.sum() == nv), float(fitted.sum() == nv), nag, sag, full]
            for c, v in zip(cols, vals):
                D[c].append(v)
A = {c: np.array(v) for c, v in D.items()}
N = len(A["sid"])
L = []
def out(*a):
    line = " ".join(str(x) for x in a); L.append(line); print(line, flush=True)

def pct(x, qs=(1, 10, 50, 90, 99)):
    x = x[np.isfinite(x)]
    return "n=%d " % len(x) + " ".join("%g" % v for v in np.round(np.percentile(x, qs), 5)) if len(x) else "n=0"

out("D18 CENSUS C0 (clock-free, one-star distributions + neighbour distances only)")
out("chunks", len(files), "metas", len(metas), "rows read", nrow, "rows expected", expect, "duplicates",
    N - len(np.unique(A["sid"])))
d_ly = 1000.0 / A["plx"] * LY
poe = A["plx"] / A["plxe"]
out("\n1. COUNTS by distance (ly), all downloaded rows (parallax > 2.0 mas)")
for lo, hi in [(0, 100), (100, 200), (200, 400), (400, 700), (700, 1000), (1000, 1305), (1305, 1631)]:
    m = (d_ly >= lo) & (d_ly < hi)
    out("  %5d-%5d ly: %8d   median G %.2f  median parallax/error %.0f  median line-of-sight error %.2f ly" % (
        lo, hi, m.sum(), np.nanmedian(A["g"][m]) if m.any() else np.nan, np.nanmedian(poe[m]) if m.any() else np.nan,
        np.nanmedian((d_ly / poe)[m]) if m.any() else np.nan))
out("\n2. CUT TABLE (provisional S1-S3 values of the draft)")
c1 = (A["plx"] > 2.5) & (poe > 50)
c2 = c1 & (A["P"] >= 1) & (A["P"] <= 45)
c3 = c2 & (A["ruwe"] < 1.4)
out("  all", N, "| S1 plx>2.5 & plx/err>50:", c1.sum(), "| +S2 1<=P<=45 d:", c2.sum(), "| +RUWE<1.4:", c3.sum())
out("  (S3 binary tables and the S4 main-sequence cut are not applied here)")
out("  best_rotation_period_fap percentiles 1/10/50/90/99:", pct(A["fap"]))
out("  P = 0 or not finite:", int((~(A["P"] > 0)).sum()))
out("\n3. PERIOD ERRORS")
out("  quoted error / P  percentiles:", pct(A["Pq"] / A["P"]))
out("  quoted error exactly 0:", int((A["Pq"] == 0).sum()))
out("  count of segments with FAP <= 0.025 equals num_valid_segments in fraction of stars:", round(float(np.mean(A["agree"])), 4),
    "| count with finite sine term equals it:", round(float(np.mean(A["agree2"])), 4))
hp = A["P"] > 0
out("  RELIABILITY TIERS among stars with a period (accepted sub-segments within 20% of the best period):")
out("    gold (>= 2): %d (%.1f%%) | silver (1): %d (%.1f%%) | none (whole series only / no match): %d (%.1f%%)" % (
    (hp & (A["nag"] >= 2)).sum(), 100 * np.mean(A["nag"][hp] >= 2), (hp & (A["nag"] == 1)).sum(), 100 * np.mean(A["nag"][hp] == 1),
    (hp & (A["nag"] == 0)).sum(), 100 * np.mean(A["nag"][hp] == 0)))
out("    >= 3 agreeing: %d | >= 4 agreeing: %d | whole-series segment agrees with best: %.1f%%" % (
    (A["nag"] >= 3).sum(), (A["nag"] >= 4).sum(), 100 * np.mean(A["full"][hp])))
out("    gold-class error of the mean period, as a fraction of P, percentiles:", pct(A["sag"]))
g2 = (A["plx"] > 2.5) & (A["plx"] / A["plxe"] > 50) & (A["P"] >= 1) & (A["P"] <= 45) & (A["ruwe"] < 1.4) & (A["nag"] >= 2)
out("    gold AND provisional S1-S3:", g2.sum(), "| by |ecliptic latitude| band 0-15/15-30/30-42/42-48/48-60/60-90:",
    [int((g2 & (np.abs(A["elat"]) >= lo) & (np.abs(A["elat"]) < hi)).sum()) for lo, hi in [(0, 15), (15, 30), (30, 42), (42, 48), (48, 60), (60, 90)]])
for k in (1, 2, 3, 4):
    out("  stars with >= %d valid segments: %d (%.1f%%); >= %d valid NON-OVERLAPPING: %d (%.1f%%)" % (
        k, (A["nvs"] >= k).sum(), 100 * np.mean(A["nvs"] >= k), k, (A["nkeep"] >= k).sum(), 100 * np.mean(A["nkeep"] >= k)))
out("  empirical fractional period scatter s (>= 2 non-overlapping segments) percentiles:", pct(A["s"]))
for lo, hi in [(0.5, 0.9), (0.9, 1.3), (1.3, 1.8), (1.8, 2.5), (2.5, 4.0)]:
    m = (A["bprp"] >= lo) & (A["bprp"] < hi)
    out("    BP-RP %.1f-%.1f: s %s" % (lo, hi, pct(A["s"][m], (10, 50, 90))))
out("\n4. ALIAS MAP: log10(P) histogram, 0.005 dex bins, per |ecliptic latitude| band; bins > 3x local median listed")
edges = np.arange(-1.0, 2.0001, 0.005)
bands = [(0, 15), (15, 30), (30, 42), (42, 48), (48, 60), (60, 90)]
H = {}
lp = np.log10(np.where(A["P"] > 0, A["P"], np.nan))
alias = []
for lo, hi in bands + [(0, 90)]:
    m = (np.abs(A["elat"]) >= lo) & (np.abs(A["elat"]) < hi) & np.isfinite(lp)
    h, _ = np.histogram(lp[m], edges)
    H["h_%d_%d" % (lo, hi)] = h
    hits = []
    for i in range(len(h)):
        a = max(0, i - 12); b = min(len(h), i + 13)
        nb = np.r_[h[a:max(a, i - 2)], h[i + 3:b]]
        if len(nb) >= 8 and h[i] >= 30 and h[i] > 3 * max(np.median(nb), 1):
            hits.append((round(10 ** (edges[i] + 0.0025), 4), int(h[i]), int(np.median(nb))))
    out("  |beta| %2d-%2d: %8d stars, %d pile-up bins" % (lo, hi, m.sum(), len(hits)))
    for p, c, nbm in hits[:40]:
        out("      P = %8.4f d  count %6d  neighbours %5d" % (p, c, nbm))
    alias += [(lo, hi) + x for x in hits]
out("  coarse log10(P) histogram, all stars (0.1 dex):",
    list(zip(np.round(np.arange(-1, 2, 0.1), 1).tolist(), np.histogram(lp[np.isfinite(lp)], np.arange(-1, 2.01, 0.1))[0].tolist())))
out("\n5. COLOUR - ABSOLUTE MAGNITUDE density (for drawing the S4 cut later): saved in c0_hist.npz (cmd)")
MG = A["g"] + 5 * np.log10(A["plx"] / 100.0)
cmd, xe, ye = np.histogram2d(A["bprp"][c3 & np.isfinite(A["bprp"])], MG[c3 & np.isfinite(A["bprp"])],
                             [np.arange(0, 4.01, 0.1), np.arange(-2, 14.01, 0.25)])
out("  S1-S3 sample: BP-RP percentiles", pct(A["bprp"][c3]), "| M_G percentiles", pct(MG[c3]))
out("\n6. NEIGHBOUR DISTANCES (geometry only) in the provisional S1-S3 sample, ly")
try:
    from scipy.spatial import cKDTree
    lr, br = np.radians(A["l"][c3]), np.radians(A["b"][c3])
    xyz = (d_ly[c3])[:, None] * np.c_[np.cos(br) * np.cos(lr), np.cos(br) * np.sin(lr), np.sin(br)]
    tree = cKDTree(xyz)
    dd, _ = tree.query(xyz, k=64, workers=8)
    los = (d_ly / poe)[c3]
    for k in (16, 32, 64):
        r = dd[:, k - 1]
        ok = (r <= 120)
        ok3 = ok & (los <= r / 3)
        out("  k=%2d: radius percentiles %s | groups with radius <= 120 ly: %d (%.1f%%) | centre star also has "
            "line-of-sight error <= radius/3: %d" % (k, pct(r, (5, 25, 50, 75, 95)), ok.sum(), 100 * ok.mean(), ok3.sum()))
        for lo, hi in [(0, 200), (200, 400), (400, 700), (700, 1000), (1000, 1305)]:
            m = (d_ly[c3] >= lo) & (d_ly[c3] < hi)
            if m.any():
                out("        %4d-%4d ly: n %7d  median radius %6.1f ly  median line-of-sight error %5.2f ly" % (
                    lo, hi, m.sum(), np.median(r[m]), np.median(los[m])))
    H["knn16"], H["knn32"], H["knn64"] = dd[:, 15].astype("f4"), dd[:, 31].astype("f4"), dd[:, 63].astype("f4")
except Exception as e:
    out("  neighbour step failed:", repr(e))
out("\n7. ISOLATION / PALETTE OCCUPANCY (geometry only): other sample stars within R of each star")
try:
    base = (A["plx"] > 2.5) & (poe > 50) & (A["P"] >= 1) & (A["P"] <= 45) & (A["ruwe"] < 1.4)
    for label, sel in (("gold", base & (A["nag"] >= 2)), ("gold+silver", base & (A["nag"] >= 1))):
        lr, br = np.radians(A["l"][sel]), np.radians(A["b"][sel])
        dl = d_ly[sel]
        xyz = dl[:, None] * np.c_[np.cos(br) * np.cos(lr), np.cos(br) * np.sin(lr), np.sin(br)]
        tree = cKDTree(xyz)
        out("  sample %s: %d stars" % (label, sel.sum()))
        for R in (20, 30, 45, 60, 90):
            cnt = tree.query_ball_point(xyz, R, workers=8, return_length=True) - 1
            out("    R = %2d ly: neighbours median %3d  (10/90%%: %d / %d) | isolated (< 9): %5.1f%% | >= 9: %d | >= 25: %d | >= 59: %d" % (
                R, np.median(cnt), np.percentile(cnt, 10), np.percentile(cnt, 90), 100 * np.mean(cnt < 9),
                (cnt >= 9).sum(), (cnt >= 25).sum(), (cnt >= 59).sum()))
            if R == 30:
                for lo, hi in [(0, 200), (200, 400), (400, 700), (700, 1000), (1000, 1305)]:
                    m = (dl >= lo) & (dl < hi)
                    if m.any():
                        out("        %4d-%4d ly: n %7d  median neighbours within 30 ly %3d  isolated %5.1f%%" % (
                            lo, hi, m.sum(), np.median(cnt[m]), 100 * np.mean(cnt[m] < 9)))
    g = base & (A["nag"] >= 2) & np.isfinite(A["sag"]) & (A["sag"] > 0)
    med = float(np.median(A["sag"][g]))
    out("  BUDGET PER STAR: median gold e_P/P = %.4f -> levels L = ln(45)/(4 e) = %.0f -> b* = %.2f bits" % (
        med, math.log(45) / (4 * med), math.log2(math.log(45) / (4 * med))))
except Exception as e:
    out("  isolation step failed:", repr(e))
out("\n8. KINEMATIC CLASS OF GROUPS (proper motions only; no periods): tangential-velocity dispersion of each star's")
out("   k nearest gold+silver neighbours (km/s, rms of the two components about the group mean, perspective ignored)")
try:
    sel = base & (A["nag"] >= 1) & np.isfinite(A["pmra"]) & np.isfinite(A["pmdec"])
    lr, br = np.radians(A["l"][sel]), np.radians(A["b"][sel]); dl = d_ly[sel]
    xyz = dl[:, None] * np.c_[np.cos(br) * np.cos(lr), np.cos(br) * np.sin(lr), np.sin(br)]
    vt = 4.74047 * np.c_[A["pmra"][sel], A["pmdec"][sel]] / A["plx"][sel][:, None]
    tree = cKDTree(xyz)
    for k in (16, 32, 64):
        dd, ii = tree.query(xyz, k=k, workers=8)
        v = vt[ii]                                   # (n, k, 2)
        sig = np.sqrt(((v - v.mean(axis=1, keepdims=True)) ** 2).sum(axis=2).mean(axis=1) / 2.0)
        r = dd[:, -1]
        life = r / (sig * 3.3356 * math.sqrt(2.0))    # Myr to cross the group radius at the relative 1-D speed
        out("  k=%2d: dispersion percentiles %s | co-moving (< 2 km/s): %d (%.2f%%) | < 5 km/s: %d (%.2f%%)" % (
            k, pct(sig, (1, 10, 50, 90)), (sig < 2).sum(), 100 * np.mean(sig < 2), (sig < 5).sum(), 100 * np.mean(sig < 5)))
        out("        crossing time of the group radius, Myr, percentiles %s" % pct(life, (10, 50, 90, 99)))
except Exception as e:
    out("  kinematic step failed:", repr(e))
out("\n9. RADIAL VELOCITIES AND GALACTIC-CENTRE LINE (no periods)")
try:
    for label, sel in (("gold", base & (A["nag"] >= 2)), ("gold+silver", base & (A["nag"] >= 1))):
        rvok = np.isfinite(A["rv"][sel])
        xc = d_ly[sel] * np.cos(np.radians(A["b"][sel])) * np.cos(np.radians(A["l"][sel]))   # toward the centre
        out("  %s: %d stars; with a radial velocity: %d (%.1f%%); median G with / without: %.2f / %.2f" % (
            label, sel.sum(), rvok.sum(), 100 * rvok.mean(), np.nanmedian(A["g"][sel][rvok]) if rvok.any() else np.nan,
            np.nanmedian(A["g"][sel][~rvok]) if (~rvok).any() else np.nan))
        out("      extent along the centre line (ly), percentiles 1/50/99: %s; stars per 20-ly slab, median: %.0f" % (
            pct(xc, (1, 50, 99)), np.median(np.histogram(xc, np.arange(-1320, 1321, 20))[0])))
except Exception as e:
    out("  step 9 failed:", repr(e))
out("\n10. ORDER READABILITY ALONG THE GALACTIC-CENTRE LINE (geometry only), gold+silver groups of k = 32")
try:
    sel = base & (A["nag"] >= 1)
    lr, br = np.radians(A["l"][sel]), np.radians(A["b"][sel]); dl = d_ly[sel]
    unit = np.c_[np.cos(br) * np.cos(lr), np.cos(br) * np.sin(lr), np.sin(br)]
    xyz = dl[:, None] * unit
    los = (d_ly / poe)[sel]
    gc = np.array([8.122 * 3261.56, 0.0, 0.0])
    tree = cKDTree(xyz)
    dd, ii = tree.query(xyz, k=32, workers=8)
    axis = gc[None, :] - xyz; axis /= np.linalg.norm(axis, axis=1)[:, None]
    coord = np.einsum("nkj,nj->nk", xyz[ii], axis)
    spacing = (coord.max(axis=1) - coord.min(axis=1)) / 31.0
    proj_err = los[ii] * np.abs(np.einsum("nkj,nj->nk", unit[ii], axis))
    ratio = np.median(proj_err, axis=1) / spacing
    ok = ratio < 0.5
    out("  groups: %d; mean spacing along the line, ly, percentiles %s" % (len(ratio), pct(spacing, (10, 50, 90))))
    out("  median projected error / spacing percentiles %s; order readable (< 0.5): %d (%.1f%%)" % (
        pct(ratio, (10, 50, 90)), ok.sum(), 100 * ok.mean()))
    for lo, hi in [(0, 200), (200, 400), (400, 700), (700, 1000), (1000, 1305)]:
        m = (dl >= lo) & (dl < hi)
        if m.any():
            out("        %4d-%4d ly: readable %5.1f%% of %d groups" % (lo, hi, 100 * ok[m].mean(), m.sum()))
    out("\n11. GUIDING RADIUS (kinematics only; stars with a radial velocity)")
    ra, de = np.radians(A["ra"][sel]), np.radians(A["dec"][sel]); dk = 1.0 / A["plx"][sel]
    pv = 4.74047 * dk
    ph = np.c_[-np.sin(ra), np.cos(ra), np.zeros(len(ra))]
    qh = np.c_[-np.cos(ra) * np.sin(de), -np.sin(ra) * np.sin(de), np.cos(de)]
    rh = np.c_[np.cos(ra) * np.cos(de), np.sin(ra) * np.cos(de), np.sin(de)]
    v = (pv * A["pmra"][sel])[:, None] * ph + (pv * A["pmdec"][sel])[:, None] * qh + A["rv"][sel][:, None] * rh
    AG = np.array([[-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
                   [0.4941094278755837, -0.4448296299600112, 0.7469822444972189],
                   [-0.8676661490190047, -0.1980763734312015, 0.4559837761750669]])
    vg = v @ AG.T + np.array([12.9, 245.6, 7.78])
    X = xyz[:, 0] - gc[0]; Y = xyz[:, 1]
    Rg = np.abs(X * vg[:, 1] - Y * vg[:, 0]) / 233.4            # ly
    has = np.isfinite(Rg)
    out("  stars with a guiding radius: %d of %d; R_g - R0 (ly) percentiles %s" % (has.sum(), len(Rg), pct(Rg[has] - gc[0])))
    out("  rule of thumb: 1 km/s of velocity error = %.0f ly of guiding radius" % (gc[0] / 233.4))
    rg = Rg[ii]; n_has = np.isfinite(rg).sum(axis=1)
    span = np.nanpercentile(rg, 90, axis=1) - np.nanpercentile(rg, 10, axis=1)
    out("  per k=32 group: members with a guiding radius, percentiles %s; groups with >= 12: %d (%.1f%%)" % (
        pct(n_has.astype(float), (10, 50, 90)), (n_has >= 12).sum(), 100 * np.mean(n_has >= 12)))
    out("  per group: central-80%% span of guiding radii, ly, percentiles %s; span / members = typical spacing %s" % (
        pct(span, (10, 50, 90)), pct(span / np.maximum(n_has, 1), (10, 50, 90))))
except Exception as e:
    out("  step 10/11 failed:", repr(e))
np.savez_compressed(os.path.join(OUT, "c0_hist.npz"), edges=edges, cmd=cmd, cmd_x=xe, cmd_y=ye,
                    alias=np.array(alias, dtype=float), **H)
np.savez_compressed(os.path.join(OUT, "c0_stars.npz"), **A)
open(os.path.join(OUT, "C0_REPORT.txt"), "w").write("\n".join(L) + "\n")
out("\nCENSUS DONE")
