#!/usr/bin/env python3
"""D18 family S (SECONDARY statistics; LEADS ONLY, never candidates; no P or T2 threshold is touched).
Written 2026-12-06 AFTER the family P / T2 results of passes A, B and GS were known, from the sealed text D18_PREREG.txt.
  per group (strata N1, N2; k = 16, 32, 64):
    d   T1d axis: F ratio of the fit u = a + g.(r - r_centroid)            dr  T1d centre-to-edge: F ratio of u on |r - r_centroid|
    g   T1g histogram: Anderson-Darling A2 of the members' percentiles of u within their control pools (see NOTES)
    h   T1h neighbour likeness: Spearman correlation over member pairs of separation and |u_i - u_j|
  catalogue-wide, per stratum and k:
    ep  T1e audience axis, primary: F-weighted mean of 1 - |sin b_g|     es  secondary: F-weighted mean of |cos(g, centre line)|
    i   T1i stacked histogram: squared length of (histogram of u over non-overlapping groups - its null mean)
    ma, mb  T1m stacked order: mean signed lag-1 serial correlation over non-overlapping eligible groups (orders a, b)
  catalogue-wide, null by rotation:  T1k radial tape.
Null realisations are the SAME relabellings as family P (same seeds, same draw order): default_rng([18, phase, r]).
NOTES (choices the sealed text leaves open, fixed here before any family-S number of the real catalogue was computed):
  T1g  "members' u against the pooled u of their controls" is computed as the one-sample A2 against uniform of each
       member's percentile of u inside its own N2 pool; in a null realisation the percentile travels with the donor
       (the construction the sealing record uses for T2).
  T1i  the controls' histogram is the mean histogram of the 200 standardising realisations (their members' values ARE
       control values); range -2..2 dex in 0.02-dex bins.
  T1e  primary: groups whose fitted axis is within 30 deg of our line of sight are left out; secondary: groups whose
       line of sight is within 30 deg of the group-to-centre line are left out. One-sided (excess toward the plane /
       the centre line). T1m is two-sided (|z|). T1d, T1g, T1h one-sided.
  T1h  pairs closer than 3x their combined line-of-sight error are left out; a group needs >= 30 pairs.
  T1k  slabs 20/40/80/160 ly with >= 20 stars, running median over 800 ly (evaluated per 20-ly slab), F ratio maximised
       over the widths; 1,000 random directions from default_rng([18, 5, 0]).
  Family S per stratum: balanced max-T over all keys above (as d18_balance.py), threshold = 10th largest of 1,000.
Usage: d18_sec.py <prep_dir> <out_dir> <nproc>"""
import os, sys, json, math, time
import numpy as np
from multiprocessing import Pool
from scipy.stats import kstest

PREP, OUT, NPROC = sys.argv[1], sys.argv[2], int(sys.argv[3])
NSTD, NMAXT, NDRY = (int(x) for x in os.environ.get("D18_COUNTS", "200,1000,50").split(","))
os.makedirs(OUT, exist_ok=True)
PAR = json.load(open(os.path.join(PREP, "params.json")))
Z = np.load(os.path.join(PREP, "prep.npz"))
KS = (16, 32, 64)
U0 = Z["u"].astype("f8"); XYZ = Z["xyz"].astype("f8"); RSTAR = Z["r_star"].astype("f8"); LOS = Z["los"].astype("f8")
IDX = Z["idx"]; NS = len(U0); NG = IDX.shape[0]
N2O, N2LO, N2HI = Z["n2_order"], Z["n2_lo"].astype(np.int64), Z["n2_hi"].astype(np.int64)
N1P, N1I = Z["n1_indptr"], Z["n1_ind"]; N1S = np.diff(N1P)
POOL_MIN = PAR["pool_min"]
GC = np.array([PAR["r0_kpc"] * 3261.5638, 0.0, 0.0])
STRAT = {k: Z["strat%d" % k] for k in KS}
ROWS = {(k, s): np.where(STRAT[k] == s)[0] for k in KS for s in (1, 2)}
OA = {k: Z["oa%d" % k] for k in KS}; OB = {k: Z["ob%d" % k] for k in KS}
OKA = {k: Z["oka%d" % k] for k in KS}; OKB = {k: Z["okb%d" % k] for k in KS}
NONOV = {k: Z["nonov%d" % k] for k in KS}
GSTATS = ("d", "dr", "g", "h")
HB = 200
LOG = []


def out(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


# ---------- static tables ----------
def pool_percentile():
    v = np.full(NS, 0.5)
    for i in range(NS):
        lo, hi = N2LO[i], N2HI[i]
        if hi - lo - 1 >= POOL_MIN:
            pu = U0[N2O[lo:hi]]
            v[i] = ((pu < U0[i]).sum() + 0.5 * (pu == U0[i]).sum()) / (hi - lo)
    return np.clip(v, 1e-4, 1 - 1e-4)


V0 = pool_percentile()
UK = np.random.default_rng([18, 3, 999]).permutation(U0) if os.environ.get("D18_FAKE") else U0   # T1k input
GEO = {}; PAIR = {}
for k in KS:
    rows = np.concatenate([ROWS[(k, 1)], ROWS[(k, 2)]]); rows.sort()
    mem = IDX[rows, :k]
    X = XYZ[mem]; cen = X.mean(axis=1); Xc = X - cen[:, None, :]
    Q, R = np.linalg.qr(Xc)
    rho = np.sqrt((Xc ** 2).sum(axis=2)); rho -= rho.mean(axis=1, keepdims=True)
    rho /= np.sqrt((rho ** 2).sum(axis=1, keepdims=True))
    losdir = cen / np.linalg.norm(cen, axis=1, keepdims=True)
    cl = GC[None, :] - cen; cl /= np.linalg.norm(cl, axis=1, keepdims=True)
    keep_s = np.abs((losdir * cl).sum(axis=1)) < math.cos(math.radians(30.0))
    GEO[k] = dict(rows=rows, Q=Q.astype("f4"), Rinv=np.linalg.inv(R), rho=rho.astype("f4"), los=losdir, cl=cl, keep_s=keep_s,
                  st=STRAT[k][rows])
    iu, ju = np.triu_indices(k, 1); npair = len(iu)
    A = np.zeros((len(rows), npair), np.float32); VAL = np.zeros((len(rows), npair), bool); NV = np.zeros(len(rows))
    for a in range(0, len(rows), 4000):
        b = min(len(rows), a + 4000)
        x = X[a:b]; sep = np.sqrt(((x[:, iu] - x[:, ju]) ** 2).sum(axis=2))
        le = LOS[mem[a:b]]; comb = np.sqrt(le[:, iu] ** 2 + le[:, ju] ** 2)
        val = sep >= 3.0 * comb; nv = val.sum(axis=1)
        order = np.argsort(np.where(val, sep, np.inf), axis=1, kind="stable")
        rk = np.empty_like(order); np.put_along_axis(rk, order, np.broadcast_to(np.arange(npair), order.shape), axis=1)
        c = rk - (nv[:, None] - 1) / 2.0
        nrm = np.sqrt(np.maximum(nv * (nv.astype("f8") ** 2 - 1) / 12.0, 1.0))
        A[a:b] = np.where(val, c / nrm[:, None], 0.0); VAL[a:b] = val; NV[a:b] = nv
    PAIR[k] = dict(iu=iu, ju=ju, A=A, VAL=VAL, nrm=np.sqrt(np.maximum(NV * (NV ** 2 - 1) / 12.0, 1.0)), ok=NV >= 30)
    del X, Xc, Q, R


def draw_n2(rng):
    don = np.arange(NS); size = N2HI - N2LO
    todo = np.where(size - 1 >= POOL_MIN)[0]
    for _ in range(8):
        if not len(todo):
            break
        cand = N2O[N2LO[todo] + np.floor(rng.random(len(todo)) * size[todo]).astype(np.int64)]
        d = np.sqrt(((XYZ[cand] - XYZ[todo]) ** 2).sum(axis=1))
        good = (cand != todo) & (d > 3.0 * RSTAR[todo])
        don[todo[good]] = cand[good]; todo = todo[~good]
    return don


def draw_n1(rng):
    don = np.arange(NS); ok = np.where(N1S >= POOL_MIN)[0]
    don[ok] = N1I[N1P[ok] + np.floor(rng.random(len(ok)) * N1S[ok]).astype(np.int64)]
    return don


def serial1(u, O):
    pad = O < 0
    x = u[np.where(pad, 0, O)]; x[pad] = np.nan
    x = x - np.nanmean(x, axis=1, keepdims=True); x[pad] = 0.0
    den = (x * x).sum(axis=1)
    return (x[:, :-1] * x[:, 1:]).sum(axis=1) / np.where(den > 0, den, np.nan)


def score(vals):
    """vals: {stratum: (u, v)}. Returns per-group arrays R[(stat, k)] (length NG) and catalogue numbers C[name]."""
    R = {(s, k): np.full(NG, np.nan, np.float32) for s in GSTATS for k in KS}
    C = {}; H = {}
    for k in KS:
        G = GEO[k]; PR = PAIR[k]; rows = G["rows"]; mem = IDX[rows, :k]
        for st in (1, 2):
            sel = np.where(G["st"] == st)[0]
            if not len(sel):
                continue
            u, v = vals[st]
            gr = rows[sel]; um = u[mem[sel]]
            uc = um - um.mean(axis=1, keepdims=True); ss = (uc * uc).sum(axis=1); ss = np.where(ss > 0, ss, np.nan)
            b = np.einsum("nki,nk->ni", G["Q"][sel], uc)
            r2 = np.clip((b * b).sum(axis=1) / ss, 0, 1 - 1e-9)
            F = (r2 / 3.0) / ((1 - r2) / (k - 4.0))
            R[("d", k)][gr] = F
            r2r = np.clip((G["rho"][sel] * uc).sum(axis=1) ** 2 / ss, 0, 1 - 1e-9)
            R[("dr", k)][gr] = r2r * (k - 2.0) / (1 - r2r)
            # T1e
            g = np.einsum("nij,nj->ni", G["Rinv"][sel], b); gn = np.linalg.norm(g, axis=1); gn = np.where(gn > 0, gn, np.nan)
            gh = g / gn[:, None]
            w = np.where(np.isfinite(F) & np.isfinite(gn), F, 0.0)
            wp = w * (np.abs((gh * G["los"][sel]).sum(axis=1)) < math.cos(math.radians(30.0)))
            C["%d_ep%d" % (st, k)] = float(np.nansum(wp * (1 - np.abs(gh[:, 2]))) / max(wp.sum(), 1e-12))
            ws = w * G["keep_s"][sel]
            C["%d_es%d" % (st, k)] = float(np.nansum(ws * np.abs((gh * G["cl"][sel]).sum(axis=1))) / max(ws.sum(), 1e-12))
            # T1g
            vs = np.sort(v[mem[sel]], axis=1); i = np.arange(1, k + 1)
            R[("g", k)][gr] = -k - ((2 * i - 1)[None, :] * (np.log(vs) + np.log(1 - vs[:, ::-1]))).sum(axis=1) / k
            # T1h
            hh = np.full(len(sel), np.nan); jj = np.arange(len(PR["iu"]), dtype=np.float32)
            for a in range(0, len(sel), 2000):
                s2 = sel[a:a + 2000]; uu = um[a:a + 2000].astype(np.float32)
                du = np.abs(uu[:, PR["iu"]] - uu[:, PR["ju"]]); du[~PR["VAL"][s2]] = np.inf
                order = np.argsort(du, axis=1)
                hh[a:a + 2000] = (np.take_along_axis(PR["A"][s2], order, axis=1) @ jj) / PR["nrm"][s2]
            hh[~PR["ok"][sel]] = np.nan
            R[("h", k)][gr] = hh
            # T1i
            no = NONOV[k][gr]
            H["%d_i%d" % (st, k)] = np.bincount(np.clip(((u[mem[sel][no]].ravel() + 2.0) / 0.02).astype(np.int64), 0, HB - 1),
                                                minlength=HB).astype(np.float64) / max(int(no.sum()), 1)
            # T1m
            for nm, O, OK in (("ma", OA[k], OKA[k]), ("mb", OB[k], OKB[k])):
                e = gr[no & OK[gr]]
                C["%d_%s%d" % (st, nm, k)] = float(np.nanmean(serial1(u, O[e]))) if len(e) >= 30 else float("nan")
    return R, C, H


def realisation(args):
    phase, r = args
    rng = np.random.default_rng([18, phase, r])
    d1 = draw_n1(rng); d2 = draw_n2(rng)
    return (phase, r) + score({1: (U0[d1], V0[d1]), 2: (U0[d2], V0[d2])})


def tape_dir(n):
    c = XYZ @ n
    o = np.argsort(c); cs = c[o]; us = UK[o]
    fine = np.floor(cs / 20.0).astype(np.int64); f0 = fine.min(); fine -= f0
    med = np.zeros(fine.max() + 1)
    for s in range(len(med)):
        mid = (s + f0 + 0.5) * 20.0
        a, b = np.searchsorted(cs, [mid - 400.0, mid + 400.0])
        med[s] = np.median(us[a:b]) if b > a else 0.0
    res = us - med[fine]
    best = 0.0
    for w in (20.0, 40.0, 80.0, 160.0):
        sl = np.floor(cs / w).astype(np.int64); sl -= sl.min()
        cnt = np.bincount(sl); sm = np.bincount(sl, res)
        keep = cnt >= 20; inb = keep[sl]
        if keep.sum() < 3:
            continue
        ms = sm[keep] / cnt[keep]; tot = res[inb].mean()
        ssb = (cnt[keep] * (ms - tot) ** 2).sum() / (keep.sum() - 1)
        mf = np.zeros(len(cnt)); mf[keep] = ms
        ssw = ((res[inb] - mf[sl[inb]]) ** 2).sum() / (inb.sum() - keep.sum())
        best = max(best, ssb / ssw)
    return best


def balanced(pers):
    keys = sorted(pers[0].keys()); cal = {}
    for kk in keys:
        v = np.array([d[kk] for d in pers], float); fin = np.isfinite(v)
        if fin.mean() < 0.9:
            continue
        med, q90 = np.percentile(v[fin], [50, 90])
        if q90 > med:
            cal[kk] = (float(med), float(q90 - med))
    return cal


def famstat(per, cal, bad=()):
    o = {"S1": -np.inf, "S2": -np.inf}
    for kk, (med, sc) in cal.items():
        if kk in bad:
            continue
        v = per.get(kk, np.nan)
        if np.isfinite(v):
            f = "S" + kk[0]; o[f] = max(o[f], (v - med) / sc)
    return o


def main():
    t0 = time.time()
    out("D18 FAMILY S (SECONDARY: LEADS ONLY) | prep", PREP, "| groups N1/N2 per k:", {k: (len(ROWS[(k, 1)]), len(ROWS[(k, 2)])) for k in KS})
    pool = Pool(NPROC)
    # ---- standardisation
    acc = {key: dict(s=np.zeros(NG), ss=np.zeros(NG), n=np.zeros(NG, np.int32), t1=np.full(NG, -np.inf, np.float32),
                     t2=np.full(NG, -np.inf, np.float32)) for key in ((s, k) for s in GSTATS for k in KS)}
    Cs = []; Hs = []
    for i, (_, r, R, C, H) in enumerate(pool.imap_unordered(realisation, [(1, r) for r in range(NSTD)])):
        for key, x in R.items():
            a = acc[key]; ok = np.isfinite(x); xx = np.where(ok, x, 0.0).astype("f8")
            a["s"] += xx; a["ss"] += xx * xx; a["n"] += ok
            xm = np.where(ok, x, -np.inf).astype(np.float32)
            nt = np.maximum(a["t1"], xm); a["t2"] = np.maximum(a["t2"], np.minimum(a["t1"], xm)); a["t1"] = nt
        Cs.append(C); Hs.append(H)
        if i % 20 == 0:
            print("std", i + 1, "%.0f s" % (time.time() - t0), flush=True)
    MU = {}; SD = {}; Q99 = {}
    for key, a in acc.items():
        nn = np.maximum(a["n"], 1); mu = a["s"] / nn
        var = np.maximum(a["ss"] / nn - mu * mu, 0) * nn / np.maximum(nn - 1, 1)
        sd = np.sqrt(var); bad = ~((sd > 0) & (a["n"] >= NSTD // 2))
        MU[key] = mu; SD[key] = np.where(bad, np.nan, sd); Q99[key] = a["t2"]
    HM = {kk: np.mean([h[kk] for h in Hs], axis=0) for kk in Hs[0]}

    def catnums(C, H):
        d = dict(C)
        for kk, h in H.items():
            d[kk] = float(((h - HM[kk]) ** 2).sum())
        return d
    cs = [catnums(C, H) for C, H in zip(Cs, Hs)]
    CMU = {kk: float(np.nanmean([c[kk] for c in cs])) for kk in cs[0]}
    CSD = {kk: float(np.nanstd([c[kk] for c in cs], ddof=1)) for kk in cs[0]}

    def zall(R, C, H):
        Zg = {key: (R[key] - MU[key]) / SD[key] for key in R}
        zc = {}
        for kk, v in catnums(C, H).items():
            z = (v - CMU[kk]) / CSD[kk] if CSD[kk] > 0 else float("nan")
            zc[kk] = abs(z) if "_m" in kk else z
        per = dict(zc)
        for (s, k), z in Zg.items():
            for st in (1, 2):
                zz = z[ROWS[(k, st)]]
                per["%d_%s%d" % (st, s, k)] = float(np.nanmax(zz)) if np.isfinite(zz).any() else float("nan")
        return Zg, zc, per
    out("STD DONE %d realisations %.0f s" % (NSTD, time.time() - t0))
    # ---- max-T
    pers = [None] * NMAXT; gmax = {key: np.full(NG, -np.inf, np.float32) for key in acc}
    for i, (_, r, R, C, H) in enumerate(pool.imap_unordered(realisation, [(2, r) for r in range(NMAXT)])):
        Zg, zc, per = zall(R, C, H); pers[r] = per
        for key, z in Zg.items():
            np.fmax(gmax[key], z.astype(np.float32), out=gmax[key])
        if i % 50 == 0:
            print("maxt", i + 1, "%.0f s" % (time.time() - t0), flush=True)
    out("MAXT DONE %d realisations %.0f s" % (NMAXT, time.time() - t0))
    # ---- dry gates
    dry = {}; g1 = {}
    for (_, r, R, C, H) in pool.imap_unordered(realisation, [(3, r) for r in range(1, NDRY + 1)]):
        Zg, zc, per = zall(R, C, H); dry[r] = per
        if r == 1:
            for (s, k), x in R.items():
                for st in (1, 2):
                    rows = ROWS[(k, st)]; ok = np.isfinite(x[rows]) & np.isfinite(Q99[(s, k)][rows])
                    if ok.sum() >= 200:
                        g1["%d_%s%d" % (st, s, k)] = (int(ok.sum()), float(np.mean(x[rows][ok] > Q99[(s, k)][rows][ok])))
    out("\nG1 (dry realisation 1: fraction of groups beyond their own 2nd-largest-of-%d null value; pass 0.5%%-2%%)" % NSTD)
    bad = set()
    for kk in sorted(g1):
        n, f = g1[kk]; okk = 0.005 <= f <= 0.02
        if not okk:
            bad.add(kk)
        out("   %-8s groups %7d  fraction %.4f  %s" % (kk, n, f, "pass" if okk else "FAIL -> not calibrated"))
    cal = balanced(pers)
    fn = {f: np.array([famstat(p, cal, bad)[f] for p in pers]) for f in ("S1", "S2")}
    nth = max(1, NMAXT // 100)
    thr = {f: float(np.sort(v)[-nth]) for f, v in fn.items()}
    okfam = {}
    out("G2 (ranks of the %d dry family statistics among the max-T ones: KS p > 0.01 and at most 3 above threshold)" % NDRY)
    for f in ("S1", "S2"):
        dv = np.array([famstat(dry[r], cal, bad)[f] for r in sorted(dry)])
        ranks = np.array([(fn[f] < x).mean() for x in dv]); p = kstest(ranks, "uniform").pvalue; ab = int((dv > thr[f]).sum())
        okfam[f] = bool(p > 0.01 and ab <= 3)
        out("   family %s  KS p %.3f  above threshold %d  balanced threshold %.3f  %s" % (f, p, ab, thr[f], "pass" if okfam[f] else "FAIL"))
    zthr = {kk: med + thr["S" + kk[0]] * sc for kk, (med, sc) in cal.items() if kk not in bad}
    out("   per-key z thresholds:", {kk: round(v, 2) for kk, v in sorted(zthr.items())})
    open(os.path.join(OUT, "D18_RESULT_S.txt"), "w").write("\n".join(LOG) + "\n")
    if not (okfam["S1"] or okfam["S2"]):
        out("GATES FAILED for both strata: the real catalogue is NOT scored"); pool.close()
        open(os.path.join(OUT, "D18_RESULT_S.txt"), "w").write("\n".join(LOG) + "\n"); return
    # ---- real catalogue
    if os.environ.get("D18_FAKE"):
        out("\n*** REHEARSAL: null realisation (3, 999) stands in for the catalogue; T1k uses shuffled u ***")
        _, _, R, C, H = realisation((3, 999))
    else:
        R, C, H = score({1: (U0, V0), 2: (U0, V0)})
    Zg, zc, per = zall(R, C, H)
    fr = famstat(per, cal, bad)
    out("\nREAL CATALOGUE (family S: LEADS ONLY)")
    for f in ("S1", "S2"):
        if not okfam[f]:
            out("   family %s: gate G2 failed, NOT CALIBRATED, not reported" % f); continue
        out("   family %s (%s): balanced statistic %.3f  threshold %.3f  family-wise p %.4f" % (
            f, "N1 local-sky controls" if f == "S1" else "N2 scan-matched", fr[f], thr[f], (1 + (fn[f] >= fr[f]).sum()) / (NMAXT + 1.0)))
    names = {"d": "T1d axis", "dr": "T1d centre-to-edge", "g": "T1g histogram", "h": "T1h neighbour likeness"}
    out("\nPER-GROUP STATISTICS: largest z, threshold, groups above, and G3 (groups beyond their own largest of %d null z)" % NMAXT)
    leads = []
    for st in (1, 2):
        for s in GSTATS:
            for k in KS:
                kk = "%d_%s%d" % (st, s, k); rows = ROWS[(k, st)]; z = Zg[(s, k)][rows]; fin = np.isfinite(z)
                if not fin.any():
                    continue
                t = zthr.get(kk, np.nan); nab = int((z[fin] > t).sum()) if np.isfinite(t) else 0
                g3 = int((z[fin] > gmax[(s, k)][rows][fin]).sum()); ex = fin.sum() / (NMAXT + 1.0)
                out("   N%d %-22s k=%2d groups %6d  max z %6.2f  threshold %6.2f  above %3d | beyond null max %4d (expected %.0f)%s%s" % (
                    st, names[s], k, fin.sum(), np.nanmax(z), t, nab, g3, ex,
                    "  NOT INFORMATIVE (> 3x)" if g3 > 3 * ex and ex >= 30 else "", "  [not calibrated]" if kk in bad else ""))
                top = rows[fin][np.argsort(-z[fin])[:max(nab, 1)][:10]]
                for g in top:
                    leads.append((st, s, k, int(g), float(Zg[(s, k)][g]), bool(Zg[(s, k)][g] > t)))
    out("\nCATALOGUE-WIDE NUMBERS (z against the %d standardising realisations; T1m shown as |z|)" % NSTD)
    cn = {"ep": "T1e audience axis (plane)", "es": "T1e audience axis (centre line)", "i": "T1i stacked histogram",
          "ma": "T1m stacked order (a)", "mb": "T1m stacked order (b)"}
    for kk in sorted(zc):
        nm = kk.split("_")[1].rstrip("0123456789")
        out("   N%s %-32s k=%s  z %6.2f  threshold %s  %s" % (kk[0], cn[nm], kk.split("_")[1][len(nm):], zc[kk],
            ("%.2f" % zthr[kk]) if kk in zthr else "  -  ", ("ABOVE (lead)" if zc[kk] > zthr[kk] else "below") if kk in zthr else "not calibrated"))
    # ---- top groups (description only)
    out("\nHIGHEST GROUP OF EACH PER-GROUP STATISTIC (and every group above threshold, up to 10): description only")
    rng = np.random.default_rng([18, 6, 0])
    for st, s, k, g, zz, above in leads:
        mem = IDX[g, :k]; cen = XYZ[mem].mean(axis=0); d = np.linalg.norm(cen)
        l = math.degrees(math.atan2(cen[1], cen[0])) % 360; b = math.degrees(math.asin(cen[2] / d))
        extra = ""
        if s == "d":
            Xc = XYZ[mem] - cen; A = np.c_[np.ones(k), Xc]; u = U0[mem]
            co = np.linalg.lstsq(A, u, rcond=None)[0]; gv = co[1:]; gh = gv / np.linalg.norm(gv)
            ang = math.degrees(math.acos(min(1.0, abs(float(gh @ cen) / d))))

            def Fof(uu):
                rs = uu - A @ np.linalg.lstsq(A, uu, rcond=None)[0]; tot = ((uu - uu.mean()) ** 2).sum(); r2 = 1 - (rs @ rs) / tot
                return (r2 / 3) / ((1 - r2) / (k - 4))
            f0 = Fof(u); pp = (1 + sum(Fof(rng.permutation(u)) >= f0 for _ in range(2000))) / 2001.0
            extra = " | gradient %.3f dex per 10 ly, axis %.0f deg from our line of sight, Galactic latitude of axis %.0f deg, own-member permutation p %.4f" % (
                np.linalg.norm(gv) * 10, ang, math.degrees(math.asin(abs(gh[2]))), pp)
        out("   N%d %-22s k=%2d row %6d z %6.2f %s | centre l %.1f b %.1f d %.0f ly, radius %.0f ly, tangential dispersion %.1f km/s, cluster fraction %.2f%s" % (
            st, names[s], k, g, zz, "ABOVE THRESHOLD (lead)" if above else "below threshold", l, b, d,
            float(Z["r%d" % k][g]), float(Z["sig%d" % k][g]), float(Z["fcl%d" % k][g]), extra))
    # ---- T1k radial tape, null by rotation
    rr = np.random.default_rng([18, 5, 0]); dirs = rr.standard_normal((1000, 3)); dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
    vals = np.array(pool.map(tape_dir, [np.array([1.0, 0, 0]), np.array([0, 0, 1.0]), np.array([0, 1.0, 0])] + list(dirs), chunksize=8))
    pool.close()
    fc, fp, fy = vals[:3]; rnd = vals[3:]; t10 = np.sort(rnd)[-10]
    polar = np.abs(dirs[:, 2]) > math.cos(math.radians(30.0))
    out("\nT1k RADIAL TAPE (null by rotation; 1,000 random directions)")
    out("   toward the Galactic centre: F %.3f | rank p %.4f | 10th largest of the random directions %.3f -> %s" % (
        fc, (1 + (rnd >= fc).sum()) / 1001.0, t10, "ABOVE (lead)" if fc > t10 else "below"))
    out("   random directions: median F %.3f, 90%% %.3f, max %.3f | within 30 deg of the Galactic poles (%d): median F %.3f | exactly polar F %.3f | direction of rotation F %.3f" % (
        np.median(rnd), np.percentile(rnd, 90), rnd.max(), polar.sum(), np.median(rnd[polar]), fp, fy))
    out("\nFAMILY S DONE %.0f s" % (time.time() - t0))
    open(os.path.join(OUT, "D18_RESULT_S.txt"), "w").write("\n".join(LOG) + "\n")
    json.dump({"thr": thr, "real_fam": fr, "per": per, "zc": zc, "zthr": zthr, "bad": sorted(bad), "g1": g1}, open(os.path.join(OUT, "sec.json"), "w"))
    np.savez(os.path.join(OUT, "sec_real.npz"), **{"z_%s%d" % key: v.astype(np.float32) for key, v in Zg.items()})


if __name__ == "__main__":
    main()
