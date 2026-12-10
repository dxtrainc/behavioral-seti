#!/usr/bin/env python3
"""D22 feasibility (before any registration). Geometry and catalogue-wide quantities only; no statistic of a spatial group's
brightness values. F1: how many pairs of transits of different members of a group fall within a time window (times only).
F2: the correlation of standardised G residuals of pairs of stars close on the sky but MORE than 300 ly apart in space
(not neighbours): the floor set by shared calibration errors, by angular separation and time difference.
Usage: d22_feas.py   (sample: D20 pass K geometry)"""
import os, sys, glob
sys.path.insert(0, os.path.expanduser("~/d20"))
import nopandas, numpy as np, pyarrow.parquet as pq
H = os.path.expanduser; OUT = H("~/d22"); os.makedirs(OUT, exist_ok=True); L = []
def out(*a):
    L.append(" ".join(str(x) for x in a)); print(L[-1], flush=True)
Z = np.load(H("~/d20/geom/K/prep.npz"), allow_pickle=True); sid = Z["sid"].astype(np.int64); NS = len(sid); so = np.argsort(sid)
cache = os.path.join(OUT, "ep_K.npz")
if not os.path.exists(cache):
    S, T, F, E = [], [], [], []
    for f in sorted(glob.glob(H("~/d20/parts/*.parquet"))):
        t = pq.read_table(f, columns=["source_id", "g_obs_time", "g_flux", "g_flux_error"])
        if t.num_rows:
            s = t["source_id"].to_numpy(); m = np.isin(s, sid)
            if m.any():
                S.append(s[m]); T.append(t["g_obs_time"].to_numpy(zero_copy_only=False)[m]); F.append(t["g_flux"].to_numpy(zero_copy_only=False)[m]); E.append(t["g_flux_error"].to_numpy(zero_copy_only=False)[m])
    S, T, F, E = map(np.concatenate, (S, T, F, E)); star = so[np.searchsorted(sid[so], S)]
    np.savez(cache, star=star.astype(np.int32), t=T, f=F.astype("f4"), e=E.astype("f4"))
C = np.load(cache); star, t, f = C["star"], C["t"], C["f"].astype("f8")
ok = np.isfinite(t) & (f > 0); star, t, f = star[ok], t[ok], f[ok]; o = np.lexsort((t, star)); star, t, f = star[o], t[o], f[o]
ptr = np.searchsorted(star, np.arange(NS + 1)); mag = -2.5 * np.log10(f); x = np.full(len(t), np.nan)
for i in range(NS):
    a, b = ptr[i], ptr[i + 1]
    if b - a >= 30:
        m = mag[a:b]; med = np.median(m); md = 1.4826 * np.median(np.abs(m - med)); v = (m - med) / max(md, 1e-4); v[np.abs(v) >= 5] = np.nan; x[a:b] = v
good = np.isfinite(x); nper = np.diff(ptr)
out("D22 FEASIBILITY | sample D20 pass K", NS, "stars | G transits", len(t), "| per star", np.percentile(nper, [5, 50, 95]).tolist(), "| time range (d)", round(t.min(), 1), round(t.max(), 1),
    "| clean standardised transits", int(good.sum()))
dt = np.diff(t)[np.diff(star) == 0]
out("gaps between successive transits of one star (d): percentiles 5/25/50/75/95", np.round(np.percentile(dt, [5, 25, 50, 75, 95]), 3).tolist(), "| share below 0.1 d: %.2f | 0.1-0.4 d: %.2f" % (np.mean(dt < 0.1), np.mean((dt >= 0.1) & (dt < 0.4))))
WS = (0.02, 0.1, 0.5, 2.0); rng = np.random.default_rng(22)
def npairs(members, W):
    tt = np.concatenate([t[ptr[i]:ptr[i + 1]][good[ptr[i]:ptr[i + 1]]] for i in members]); lab = np.concatenate([np.full(int(good[ptr[i]:ptr[i + 1]].sum()), j) for j, i in enumerate(members)])
    o = np.argsort(tt); tt, lab = tt[o], lab[o]; hi = np.searchsorted(tt, tt + W, side="right"); tot = int((hi - np.arange(len(tt)) - 1).sum())
    same = 0
    for j in range(len(members)):
        u = tt[lab == j]; same += int((np.searchsorted(u, u + W, side="right") - np.arange(len(u)) - 1).sum())
    return tot - same
out("\nF1. pairs of transits of two DIFFERENT members within a window, 300 random N1 groups per k (median [5th, 95th pct]); a group of k has k(k-1)/2 star pairs")
for k in (16, 32, 64):
    rows = np.where(Z["strat%d" % k] == 1)[0]; rows = rng.choice(rows, 300, replace=False); ang = []
    for gi in rows[:100]:
        m = Z["idx"][gi, :k]; u = Z["xyz"][m] / np.linalg.norm(Z["xyz"][m], axis=1)[:, None]; ang.append(np.degrees(np.arccos(np.clip(u @ u.T, -1, 1)))[np.triu_indices(k, 1)])
    line = "   k=%d: pair separation on the sky (deg) median %.1f, 95th pct %.1f |" % (k, np.median(np.concatenate(ang)), np.percentile(np.concatenate(ang), 95))
    for W in WS:
        n = np.array([npairs(Z["idx"][gi, :k], W) for gi in rows]); line += " within %.2f d: %d [%d, %d] |" % (W, np.median(n), np.percentile(n, 5), np.percentile(n, 95))
    out(line)
out("\nF2. mean product of standardised G residuals of two stars more than 300 ly apart in space, by separation on the sky and time difference (x 1000, +- error)")
XYZ = Z["xyz"].astype("f8"); U = XYZ / np.linalg.norm(XYZ, axis=1)[:, None]; from scipy.spatial import cKDTree
TU = cKDTree(U); G = Z["g"]
BINS = ((0, 0.5), (0.5, 2), (2, 5), (5, 10)); DT = ((0, 0.02), (0.02, 0.1), (0.1, 0.5), (0.5, 2.0))
for dm, lab in ((99, "any magnitudes"), (0.5, "G within 0.5 mag")):
    out("   " + lab)
    for lo, hi in BINS:
        acc = {d: [0.0, 0.0, 0] for d in DT}; cen = rng.choice(NS, 6000, replace=False)
        for i in cen:
            nb = np.array(TU.query_ball_point(U[i], 2 * np.sin(np.radians(hi) / 2)))
            sep = np.degrees(np.arccos(np.clip(U[nb] @ U[i], -1, 1))); nb = nb[(sep >= lo) & (sep < hi) & (nb != i) & (np.linalg.norm(XYZ[nb] - XYZ[i], axis=1) > 300) & (np.abs(G[nb] - G[i]) <= dm)]
            if not len(nb):
                continue
            j = nb[rng.integers(len(nb))]; a0, a1, b0, b1 = ptr[i], ptr[i + 1], ptr[j], ptr[j + 1]
            ta, xa = t[a0:a1][good[a0:a1]], x[a0:a1][good[a0:a1]]; tb, xb = t[b0:b1][good[b0:b1]], x[b0:b1][good[b0:b1]]
            if not len(ta) or not len(tb):
                continue
            d = np.abs(ta[:, None] - tb[None, :]); pr = xa[:, None] * xb[None, :]
            for (d0, d1) in DT:
                m = (d >= d0) & (d < d1); acc[(d0, d1)][0] += pr[m].sum(); acc[(d0, d1)][1] += (pr[m] ** 2).sum(); acc[(d0, d1)][2] += int(m.sum())
        out("     separation %.1f-%.1f deg: " % (lo, hi) + " | ".join("dt %.2f-%.2f d: %+.1f +- %.1f (%d pairs)" % (d0, d1, 1000 * a[0] / max(a[2], 1), 1000 * np.sqrt(a[1]) / max(a[2], 1), a[2]) for (d0, d1), a in acc.items()))
open(os.path.join(OUT, "FEASIBILITY.txt"), "w").write("\n".join(L) + "\n")
