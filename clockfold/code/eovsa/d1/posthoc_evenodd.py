#!/usr/bin/env python3
"""POST-HOC (not registered; cannot change the registered D1 Part R null). Even/odd UT-day split of the leading Part R test.
Registered run: leading 5.51 GHz core k=451 (1.55 h), full p 1.5e-4, even days 2.8e-7, odd 3.0e-2.
(1) The same split for the leading test of each of the 40 wrong clocks (same SC draw; lead = min p over all clocks/band sets,
    day-notch applied, no line mask): how often is one half's p this small, and how often is half << full?
(2) The true lead in each quarter of 2019 (Q1 = Feb 23 - Mar 31), and even/odd within each quarter.
(3) Even days only: the whole even-day scan of the true clocks (every clock/k/band set), so 2.8e-7 is judged against its own
    look-elsewhere (number of even-day tests), plus the distance of the lead from half-integer c/d (a 2-day pattern).
Usage: posthoc_evenodd.py [NPROC]"""
import sys, os, numpy as np
NP = int(sys.argv[1]) if len(sys.argv) > 1 else 24
os.environ.pop("DRYRUN", None)
sys.argv = ["eovsa_scale_d1r.py", os.path.expanduser("~/eovsa/y2019s/red"), os.path.expanduser("~/radio/red"), "R", str(NP)]
sys.path.insert(0, os.path.expanduser("~/eovsa")); os.chdir(os.path.expanduser("~/eovsa"))
import eovsa_scale_d1r as E
from multiprocessing import Pool
from carrington import L0_deg
T, Y, SID, BAND, BL, fc, NS = E.build("quad"); NSER = len(BAND)
L0 = L0_deg(T); frac = (-L0 / 360) % 1; phic = frac + np.round(T / 27.2753 - frac)
BASE = {"carr": phic, "eq": phic + (E.W_EQ - E.W_CARR) * T / 360.0, "core": phic + (E.W_CORE - E.W_CARR) * T / 360.0,
        "carrS": T * E.RATE["carrS"], "eqS": T * E.RATE["eqS"], "coreS": T * E.RATE["coreS"]}
rng = np.random.default_rng(11); SC = np.concatenate([[1.0], 1 + rng.choice([-1, 1], 40) * rng.uniform(0.015, 0.025, 40)])
DAY = np.floor(T).astype(np.int64); EVEN = DAY % 2 == 0
def run(mask, scs, clocks):
    R = {}
    with Pool(NP) as pool:
        for c in clocks:
            jobs = []
            for s_ in range(NSER):
                m = SID == s_
                if mask is not None: m = m & mask
                jobs.append((Y[m], BASE[c][m], E.ks_for(c), scs))
            R[c] = np.array(pool.map(E.r_series, jobs, chunksize=4))
    return R
def pval(Rc, si, bset, i):
    sel = np.isin(BAND, bset); r = Rc[sel, si, i]; return float(E.gdist.sf(np.nansum(r), max(np.sum(np.isfinite(r)), 1)))
def daynotch(f): return (min(abs(f - round(f)), abs(f - round(f * E.SIDDAY) / E.SIDDAY)) < E.NOTCH) and f > 0.5
def alltests(R, si, scale):
    out = []
    for c in E.RATE:
        ks = E.ks_for(c)
        for bset, nm in E.BSETS:
            sel = np.isin(BAND, bset); r = R[c][sel, si, :]; n = np.sum(np.isfinite(r), 0); S = np.nansum(r, 0)
            p = np.where(n > 0, E.gdist.sf(S, np.maximum(n, 1)), np.nan)
            for i, k in enumerate(ks):
                f = k * scale * E.RATE[c]
                if np.isfinite(p[i]) and not daynotch(f): out.append((float(p[i]), c, nm, bset, int(k), i, f))
    return out
res = 1.0 / (T.max() - T.min())
print(f"POST-HOC even/odd check; {NSER} series, span {T.max()-T.min():.1f} d, resolution {res:.4f} c/d", flush=True)
print("(1) leading test of each clock draw (si 0 = true; 1-40 = wrong clocks), full / even / odd:", flush=True)
Rfull = run(None, SC, list(E.RATE)); rows = []
for si in range(len(SC)):
    p, c, nm, bset, k, i, f = min(alltests(Rfull, si, SC[si]))
    h = [pval(run(msk, np.array([SC[si]]), [c])[c], 0, bset, i) for msk in (EVEN, ~EVEN)]
    rows.append((si, p, min(h), max(h))); tag = "TRUE " if si == 0 else f"w{si:02d}  "
    print(f"  {tag} lead {nm:>5} {c:5s} k={k:3d} f {f:.3f} c/d: full {p:.1e}  even {h[0]:.1e}  odd {h[1]:.1e}  min-half/full {min(h)/p:.2g}", flush=True)
W = np.array(rows[1:]); t = rows[0]
print(f"  wrong clocks: min-half p <= true's {t[2]:.1e}: {int(np.sum(W[:,2] <= t[2]))}/40;  min-half/full <= true's {t[2]/t[1]:.2g}: "
      f"{int(np.sum(W[:,2]/W[:,1] <= t[2]/t[1]))}/40;  median min-half/full {np.median(W[:,2]/W[:,1]):.2g}", flush=True)
p, c, nm, bset, k, i, f = min(alltests(Rfull, 0, 1.0))
print(f"(2) true lead {nm} {c} k={k} by quarter (full / even / odd):", flush=True)
D0 = np.datetime64("2010-01-01"); qs = [("Q1 Feb23-Mar31", "2019-02-23", "2019-04-01"), ("Q2", "2019-04-01", "2019-07-01"),
                                        ("Q3", "2019-07-01", "2019-10-01"), ("Q4", "2019-10-01", "2020-01-01")]
for lab, a, b in qs:
    ta, tb = float((np.datetime64(a) - D0).astype(int)), float((np.datetime64(b) - D0).astype(int)); Q = (T >= ta) & (T < tb)
    v = [pval(run(Q & msk, np.array([1.0]), [c])[c], 0, bset, i) if msk is not None else pval(run(Q, np.array([1.0]), [c])[c], 0, bset, i)
         for msk in (None, EVEN, ~EVEN)]
    print(f"  {lab:15s} {v[0]:.1e} / {v[1]:.1e} / {v[2]:.1e}", flush=True)
print("(3) even days only, whole true-clock scan:", flush=True)
Re = run(EVEN, np.array([1.0]), list(E.RATE)); ev = sorted(alltests(Re, 0, 1.0))
print(f"  {len(ev)} even-day tests; Bonferroni 0.01/N = {0.01/len(ev):.1e}; fraction p<0.01 {100*np.mean([x[0] < 0.01 for x in ev]):.2f}%", flush=True)
for x in ev[:8]: print(f"    {x[2]:>5} {x[1]:5s} k={x[4]:3d} f {x[6]:.4f} c/d ({24/x[6]:.3f} h)  p {x[0]:.1e}  |f - nearest half-integer| = {abs(x[6]-(np.floor(x[6])+0.5))/res:.1f} res", flush=True)
f0 = 451 * E.RATE["core"]; print(f"  core k=451: f {f0:.4f} c/d; distance to 15.5 c/d {abs(f0-15.5)/res:.1f} resolution elements", flush=True)
print("DONE", flush=True)
