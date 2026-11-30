#!/usr/bin/env python3
"""d10.py -- D10 (D10_PREREG.txt): the blocked pairs of the 30-observable sweep, closed with successor records.

  d10.py joins                 -> runs/joins.txt   (join checks; part of the dry gate)
  d10.py dry                   -> runs/dry.txt     (5 realisations, b shifted by U[365, n-365] d, then the full test)
  d10.py reg                   -> runs/reg.txt
  d10.py inject                -> runs/inj.txt

The sweep machinery (runmed, clean, stat, prep, forms_pre, the 60,000-shift null, BLAKE2b seeds) is copied verbatim
from sweep30.py; only the channels and the pair list are new.
"""
import datetime as dt, hashlib as _hl, os, sys, time
from multiprocessing import Pool

import numpy as np
from scipy import stats
from scipy.ndimage import median_filter

HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); os.makedirs("runs", exist_ok=True)
H = os.path.expanduser("~")
NPROC = int(os.environ.get("D10_NPROC", "14"))
ALPHA = 0.05; NSH = 60000; MINOV = 2000
EPS = [1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1]


def say(f, s):
    print(s, flush=True); f.write(s + "\n"); f.flush()


# ------------------------------------------------------------- verbatim from sweep30.py
def _seed(*key):
    """Surrogate seed: BLAKE2b of a canonical key (hash() is salted per process)."""
    return int.from_bytes(_hl.blake2b(repr(key).encode(), digest_size=8).digest(), "little")

def runmed(y, w):
    return median_filter(y, size=w, mode="nearest")

def clean(x):
    d=np.diff(x)
    s=1.4826*np.median(np.abs(d-np.median(d)))
    if s<=0: return None
    d=np.clip(d,-3.0*s,3.0*s)
    y=np.concatenate([[x[0]],x[0]+np.cumsum(d)])
    sd=y.std()
    return (y-y.mean())/sd if sd>0 else None

def stat(x):
    z=clean(x)
    if z is None: return np.nan
    d=np.diff(z); s=d.std()
    if s<=0: return np.nan
    return float(stats.kurtosis(d,fisher=True)-4.0*np.median(np.abs(d))/s)

def daily(jd, val, grid, minpts=1):
    idx=np.digitize(jd,grid)-1
    out=np.full(len(grid)-1,np.nan)
    for k in range(len(grid)-1):
        m=idx==k
        if m.sum()>=minpts: out[k]=np.median(val[m])
    return out

def daily_pre(jdv, val, grid):
    out=np.full(len(grid)-1,np.nan)
    idx=(np.round(jdv)-grid[0]).astype(int)
    m=(idx>=0)&(idx<len(out))
    out[idx[m]]=val[m]
    return out

W=181
def prep(x):
    r=x/np.median(x)
    d=r-runmed(r,W)
    sd=d.std()
    return r, (d/sd if sd>0 else d)

def forms_pre(ra,da,rb,db):
    out={}
    out["ratio"]=ra/rb
    out["log-ratio"]=np.log(np.maximum(ra,1e-12))-np.log(np.maximum(rb,1e-12))
    out["resid-product"]=da*db
    out["resid-ratio"]=da/np.where(np.abs(db)<0.1,np.nan,db)
    return {k:v for k,v in out.items() if np.all(np.isfinite(v))}

LO,HI = 2444240.5, 2461041.5     # 1980-01-01 .. 2025-12-31
grid = np.arange(np.floor(LO), np.ceil(HI)+1, 1.0)


# ------------------------------------------------------------- channels (new)
def jd_of(d): return (d - dt.date(2000, 1, 1)).days + 2451545.0

def chan_npz(nm):
    z = np.load(H + "/chan/%s.npz" % nm); return daily_pre(z["jd"], z["v"], grid)

def by_day_median(jdv, v):
    k = np.round(jdv).astype(np.int64); u, inv = np.unique(k, return_inverse=True)
    out = np.array([np.median(v[inv == i]) for i in range(len(u))]); return u.astype(float), out

def build():
    CH = {}
    mg = np.loadtxt(H + "/mgii.csv", delimiter=",", skiprows=1)
    ok = np.isfinite(mg[:, 1]) & (mg[:, 1] > 0); CH["MgII"] = daily(mg[ok, 0], mg[ok, 1], grid)
    l = np.genfromtxt("data/lya_composite.csv", delimiter=",", skip_header=1)
    ok = np.isfinite(l[:, 1]) & (l[:, 1] > 0); CH["LYA"] = daily_pre(l[ok, 0] + 2432187.0, l[ok, 1], grid)
    for nm in ("cak_emdx", "cak_k2vk3", "cak_k3", "cak_delk1", "cme_rate", "cme_speed",
               "swics_o7to6", "swics_c6to5", "swics_avqfe", "swics_fetoo", "swics_avqsi", "swics_hetoo", "swics_avqo", "swics_ctoo"):
        CH[nm] = chan_npz(nm)
    # ISS Ca II K (cols: 2 JD, 3 K3, 4 1A index, 6 K2V/K3, 8 K1 separation)
    iss = np.genfromtxt("data/iss_cak_l3.dat", comments="#")
    for nm, c in (("emdx", 3), ("k2vk3", 5), ("k3", 2), ("delk1", 7)):
        v = iss[:, c]; ok = np.isfinite(v) & (v > 0)
        u, m = by_day_median(iss[ok, 1], v[ok]); CH["ISS_" + nm] = daily_pre(u, m, grid)
    # SWICS 2.0 daily medians (qf 0, >= 6 of 12 two-hour values)
    from pyhdf.HDF import HDF, HC
    from pyhdf.VS import VS; assert VS  # importing registers the VS interface
    sw2 = {k: ([], []) for k in ("O7to6", "C6to5", "FetoO", "avqFe")}
    for y in range(2012, 2026):
        h = HDF("data/ss2_2hr_%d.hdf" % y, HC.READ); vs = h.vstart(); vd = vs.attach(vs.next(-1))
        n, _, fields, _, _ = vd.inquire(); a = np.array(vd.read(n), dtype=object); vd.detach(); vs.end(); h.close()
        col = {f: i for i, f in enumerate(fields)}
        doy = np.array([float(r[col["day"]]) for r in a]); dd = np.floor(doy).astype(int)
        for k in sw2:
            v = np.array([float(r[col[k]]) for r in a]); q = np.array([float(r[col["qf_" + k]]) for r in a])
            ok = (v > -1e3) & (q == 0) & (v > 0)
            for d0 in np.unique(dd[ok]):
                s = ok & (dd == d0)
                if s.sum() >= 6:
                    sw2[k][0].append(jd_of(dt.date(y, 1, 1)) + d0 - 1); sw2[k][1].append(np.median(v[s]))
    SW2 = {k: daily_pre(np.array(t), np.array(v), grid) for k, (t, v) in sw2.items()}
    return CH, SW2

def bridges(CH, SW2, log=None):
    """bridged Ca II K and SWICS + the join checks of the registration"""
    out = {}; checks = []
    for nm in ("emdx", "k2vk3", "k3", "delk1"):
        sp, iss = CH["cak_" + nm], CH["ISS_" + nm]; com = np.isfinite(sp) & np.isfinite(iss)
        r = np.corrcoef(sp[com], iss[com])[0, 1]
        msp, ssp, mis, sis = sp[com].mean(), sp[com].std(), iss[com].mean(), iss[com].std()
        b = np.where(np.isfinite(iss), iss, mis + (sp - msp) * sis / ssp)
        out["CAKB_" + nm] = b
        checks.append(("CAKB_" + nm, "r on %d common days = %.3f (gate >= 0.7)" % (com.sum(), r), r >= 0.7))
    j_end = jd_of(dt.date(2011, 8, 23))
    for nm, k, kind in (("o7to6", "O7to6", "log"), ("c6to5", "C6to5", "log"), ("fetoo", "FetoO", "log"), ("avqfe", "avqFe", "lin")):
        s1, s2 = CH["swics_" + nm], SW2[k]; day = grid[:-1]
        b = np.where(day <= j_end, s1, s2); out["SWB_" + nm] = b
        w1 = (day >= jd_of(dt.date(2010, 8, 23))) & (day <= jd_of(dt.date(2011, 8, 22))) & np.isfinite(s1)
        w2 = (day >= jd_of(dt.date(2012, 6, 1))) & (day <= jd_of(dt.date(2013, 5, 31))) & np.isfinite(s2)
        if kind == "log":
            dlt = np.median(np.log10(s2[w2])) - np.median(np.log10(s1[w1])); ok = abs(dlt) <= 0.20
            txt = "median log10 2.0 (%d d) - 1.1 (%d d) = %+.3f (gate |.| <= 0.20)" % (w2.sum(), w1.sum(), dlt)
        else:
            dlt = np.median(s2[w2]) - np.median(s1[w1]); ok = abs(dlt) <= 0.5
            txt = "median 2.0 (%d d) - 1.1 (%d d) = %+.3f charge (gate |.| <= 0.5)" % (w2.sum(), w1.sum(), dlt)
        checks.append(("SWB_" + nm, txt, ok))
    return out, checks

def pairs():
    P = [("MgII", "LYA")] + [("LYA", c) for c in ("cak_emdx", "cak_k2vk3", "cak_k3", "cak_delk1")]
    P += [("LYA", "swics_" + s) for s in ("o7to6", "c6to5", "avqfe", "fetoo", "avqsi", "hetoo", "avqo", "ctoo")]
    P += [("ISS_" + c, m) for c in ("emdx", "k2vk3", "k3", "delk1") for m in ("cme_rate", "cme_speed")]
    P += [("CAKB_" + c, "SWB_" + s) for c in ("emdx", "k2vk3", "k3", "delk1") for s in ("o7to6", "c6to5", "avqfe", "fetoo")]
    return P

KNOWN = {("MgII", "LYA")} | {("LYA", "cak_" + c) for c in ("emdx", "k2vk3", "k3", "delk1")}

_ALL = None
def channels():
    global _ALL
    if _ALL is None:
        CH, SW2 = build(); B, checks = bridges(CH, SW2); CH.update(B); _ALL = (CH, checks)
    return _ALL


# ------------------------------------------------------------- one test (sweep30's one_test, keyed for D10)
def one_test(arg):
    key, fname, ra, da, rb, db = arg
    fp = forms_pre(ra, da, rb, db)
    if fname not in fp: return None
    obs = stat(fp[fname])
    if not np.isfinite(obs): return None
    r = np.random.default_rng(_seed("D10", key, fname)); null = []; n = len(rb)
    for _ in range(NSH):
        sh = int(r.integers(30, n - 30))
        fb = forms_pre(ra, da, np.roll(rb, sh), np.roll(db, sh))
        if fname not in fb: continue
        v = stat(fb[fname])
        if np.isfinite(v): null.append(v)
    if len(null) < 200: return None
    null = np.array(null)
    return dict(key=key, form=fname, obs=float(obs), p=float((1 + (null >= obs).sum()) / (1 + len(null))), nnull=len(null))

def jobs_for(CH, plist, mode="reg", real=0, inj=None):
    J = []
    for a_nm, b_nm in plist:
        a, b = CH[a_nm].copy(), CH[b_nm]
        if inj is not None and inj[0] == (a_nm, b_nm):
            eps, seed = inj[1], inj[2]; rng = np.random.default_rng(seed); q = np.empty(len(a)); s = 1.0; i = 0
            while i < len(a):
                L = max(1, int(rng.exponential(10.0))); q[i:i + L] = s; s = -s; i += L
            a = a * (1 + eps * q)
        ov = np.isfinite(a) & np.isfinite(b)
        if ov.sum() < MINOV: continue
        x, y = a[ov], b[ov]
        if mode == "dry":
            rng = np.random.default_rng(_seed("D10dry", real, a_nm, b_nm)); y = np.roll(y, int(rng.integers(365, len(y) - 365)))
        ra, da = prep(x); rb, db = prep(y)
        key = "%s / %s" % (a_nm, b_nm) + ("" if mode == "reg" else " #%s" % real)
        for fname in forms_pre(ra, da, rb, db):
            J.append((key, fname, ra, da, rb, db))
    return J


# ------------------------------------------------------------- modes
def do_joins():
    log = open("runs/joins.txt", "w"); CH, checks = channels()
    say(log, "D10 join checks %s" % dt.datetime.now().strftime("%F %T"))
    for nm, txt, ok in checks: say(log, "  %-14s %s -> %s" % (nm, txt, "PASS" if ok else "FAIL"))
    for a_nm, b_nm in pairs():
        ov = np.isfinite(CH[a_nm]) & np.isfinite(CH[b_nm]); say(log, "  overlap %-22s / %-14s %5d d" % (a_nm, b_nm, ov.sum()))

def run(mode):
    t0 = time.time(); CH, checks = channels(); failed = {nm for nm, _, ok in checks if not ok}   # exact channel names
    plist = [(a, b) for a, b in pairs() if a not in failed and b not in failed]
    log = open("runs/%s.txt" % mode, "w")
    say(log, "D10 %s %s; pairs %d (dropped by failed joins: %s)" % (mode, dt.datetime.now().strftime("%F %T"), len(plist), ", ".join(sorted(failed)) or "none"))
    reals = range(1, 6) if mode == "dry" else [0]
    J = [j for r in reals for j in jobs_for(CH, plist, mode, r)]
    with Pool(NPROC) as pool: R = [x for x in pool.map(one_test, J) if x]
    per = {r: [x for x in R if x["key"].endswith("#%s" % r)] for r in reals} if mode == "dry" else {0: R}
    nt = len(per[next(iter(per))]); thr = ALPHA / max(nt, 1)
    say(log, "tests per realisation %d; Bonferroni %.3e (alpha %.2f)" % (nt, thr, ALPHA))
    ps = np.array([x["p"] for x in R])
    for x in sorted(R, key=lambda x: x["p"])[:20]:
        pr = tuple(x["key"].split(" #")[0].split(" / ")); cls = "" if x["p"] >= thr else ("  SURVIVES - %s" % ("known physics" if pr in KNOWN else "UNEXPLAINED"))
        say(log, "  %-40s %-14s stat %8.4f  p %.2e%s" % (x["key"], x["form"], x["obs"], x["p"], cls))
    say(log, "all tests: %d; below 0.05: %.1f%%; below threshold: %d; KS vs uniform p = %.3f" % (
        len(ps), 100 * np.mean(ps < 0.05), int((ps < thr).sum()), stats.kstest(ps, "uniform").pvalue))
    if mode == "dry":
        gate = (ps < thr).sum() == 0 and 2.5 <= 100 * np.mean(ps < 0.05) <= 10 and stats.kstest(ps, "uniform").pvalue > 0.01
        say(log, "DRY GATE (tests): %s" % ("PASSED" if gate else "FAILED"))
    else:
        surv = [x for x in R if x["p"] < thr]
        say(log, "REGISTERED: %d survivors (%d known physics, %d unexplained)" % (
            len(surv), sum(tuple(x["key"].split(" / ")) in KNOWN for x in surv), sum(tuple(x["key"].split(" / ")) not in KNOWN for x in surv)))
        np.save("runs/reg_results.npy", np.array([(x["key"], x["form"], x["obs"], x["p"]) for x in R], dtype=object))
    say(log, "DONE in %.0f s" % (time.time() - t0))

def inject():
    log = open("runs/inj.txt", "w"); CH, checks = channels(); thr = None
    for ln in open("runs/reg.txt"):
        if ln.startswith("tests per realisation"): thr = float(ln.split("Bonferroni ")[1].split()[0])
    say(log, "D10 injections: a x (1 + eps q), q = +-1 telegraph (mean dwell 10 d); recovered = some form below %.3e, 5 of 5 seeds" % thr)
    for pr in (("MgII", "LYA"), ("LYA", "swics_o7to6"), ("ISS_emdx", "cme_rate"), ("CAKB_emdx", "SWB_o7to6")):
        for eps in EPS:
            keyed = [(j[0] + " seed%d" % s,) + j[1:] for s in range(5) for j in jobs_for(CH, [pr], "reg", 0, (pr, eps, 9000 + s))]
            with Pool(NPROC) as pool: R = [x for x in pool.map(one_test, keyed) if x]
            best = {}
            for x in R:
                s = x["key"].rsplit(" seed", 1)[1]; best[s] = min(best.get(s, 1.0), x["p"])
            n = sum(v < thr for v in best.values())
            say(log, "  %-24s eps %.0e: %d/5 recovered (best p %s)" % ("%s / %s" % pr, eps, n, " ".join("%.1e" % best[k] for k in sorted(best))))
            if n == 5: break
    say(log, "DONE")


if __name__ == "__main__":
    a = sys.argv[1:]
    if not a: sys.exit(__doc__)
    {"joins": do_joins, "dry": lambda: run("dry"), "reg": lambda: run("reg"), "inject": inject}.get(a[0], lambda: sys.exit(__doc__))()
