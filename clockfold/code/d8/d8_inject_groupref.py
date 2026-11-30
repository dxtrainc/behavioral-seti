#!/usr/bin/env python3
"""[SUPPLEMENTARY copy: Fe II group only, amplitudes 0.003-0.1 m/s, below the registered grid] D8 registered injections (D8_PREREG.txt SENSITIVITY). Square waves added to the RAW per-exposure velocities (before the
common mode V0 and the cleaning): (i) one line at the median per-line precision, (ii) every line of the Fe II group, (iii) the
alpha pattern (each transition window shifted by -2 c X q/omega, X scaled so the largest |shift| = A). Clocks: Carrington
k = 1000, k = 300 (registered) and the GOLF p-mode clock k = 4; plus a Carrington period sweep (8 bits, 20 min .. 4 h).
A = 0.1, 0.3, 1, 3, 10, 30 m/s; 5 random phases; recovered = p at the injected clock and harmonic below the registered
final threshold 3.04e-10. V0, each injected line's median, and the target series are recomputed exactly as d8_series.py /
fold_d8.py form them. CPU (single-harmonic folds). Usage: d8_inject.py SERIES.npz OUT.txt NPROC"""
import os, sys, json, math, numpy as np
os.environ.setdefault("OMP_NUM_THREADS", "1")
from multiprocessing import Pool
SER, OUT, NP = sys.argv[1], sys.argv[2], int(sys.argv[3])
sys.path.insert(0, os.path.expanduser("~/d8")); import d8_foldlib as FL
THR = 3.04e-10; AMPS = [0.003, 0.01, 0.03, 0.1]; NPH = 5   # SUPPLEMENTARY (beyond the registered grid): group limit refinement
Z = np.load(SER); T = Z["t"]; F1v = Z["F1v"]; W = Z["W"].astype(np.float64); V0 = Z["V0"]; DEF = json.loads(str(Z["defs"]))
G, AL = DEF["groups"], DEF["alpha"]; flag, z, ion = Z["flag"], Z["z"], Z["ion"]
WS = W.sum(1)
FL.golf_init(); B_ALL = FL.phases(T, False); PH_ALL = FL.golf_phase_cached(T, False)
def sqw(x): return np.where(np.sin(x) >= 0, 1.0, -1.0)
# target (i): the UNIQUE Fe I line whose robust F1 scatter is closest to the median over all lines
sc = 1.4826 * np.nanmedian(np.abs(F1v - np.nanmedian(F1v, 0)), 0)
fe1 = np.flatnonzero((flag == "UNIQUE") & (z == 26) & (ion == 0)); J_LINE = int(fe1[np.argmin(np.abs(sc[fe1] - np.median(sc)))])
TR = AL["transitions"]; CMS = 2.99792458e8
qs = np.array([t["q"] / (1e8 / t["lam"]) for t in TR])                         # q / omega per transition
def target_shifts(target, A):
    """per-window velocity shift amplitude (m/s) for the target"""
    if target == "line": return {J_LINE: A}
    if target == "group": return {j: A for j in G["Fe II"]}
    X = A / (2 * CMS * np.max(np.abs(qs)))                                   # delta-alpha/alpha with largest |shift| = A
    out = {}
    for t, qo in zip(TR, qs):
        for j in t["win"]: out[j] = -2 * CMS * X * qo
    return out
def form(target, F1n):
    """target series from (possibly injected) F1v, as fold_d8.series()"""
    if target == "group":
        mem = G["Fe II"]; w = W[:, mem]; x = np.column_stack([F1n[j] for j in mem]); ok = np.isfinite(x) & (w > 0); s = np.where(ok, w, 0).sum(1)
        return np.where(s > 0, np.where(ok, w * x, 0).sum(1) / np.maximum(s, 1e-30), np.nan)
    def trans(i):
        win = TR[i]["win"]; w = W[:, win]; x = np.column_stack([F1n[j] for j in win]); ok = np.isfinite(x) & (w > 0); s = np.where(ok, w, 0).sum(1)
        return np.where(s > 0, np.where(ok, w * x, 0).sum(1) / np.maximum(s, 1e-30), np.nan), np.where(s > 0, 1e6 / np.maximum(s, 1e-30), np.nan)
    num = np.zeros(len(T)); den = np.zeros(len(T))
    for p in AL["pairs"]:
        a, b = TR[p["a"]], TR[p["b"]]; va, sa = trans(p["a"]); vb, sb = trans(p["b"])
        K = -2 * CMS * (a["q"] / (1e8 / a["lam"]) - b["q"] / (1e8 / b["lam"])); d = va - vb; var = sa + sb; ok = np.isfinite(d) & np.isfinite(var)
        num += np.where(ok, d * K / var, 0); den += np.where(ok, K * K / var, 0)
    return np.where(den > 0, num / np.maximum(den, 1e-300) * 1e9, np.nan)
def inject(target, clock, k, A, ph0):
    shifts = target_shifts(target, A)
    g = sqw(2 * np.pi * (PH_ALL / k if clock == "pmode" else k * B_ALL[clock]) + ph0)
    g = np.where(np.isfinite(g), g, 0.0)                                       # outside GOLF's span: no p-mode signal
    cols = list(shifts)
    raw_minus_med = {j: F1v[:, j] / 1e3 + V0 for j in cols}                   # v - med (km/s), exactly
    s_kms = {j: shifts[j] * g / 1e3 for j in cols}
    dmed = {j: np.nanmedian(raw_minus_med[j] + s_kms[j]) for j in cols}       # change of that line's median
    dV0 = sum(np.where(W[:, j] > 0, W[:, j] * (s_kms[j] - dmed[j]), 0.0) for j in cols) / np.maximum(WS, 1e-30)
    if target == "line":
        j = J_LINE; return np.where(W[:, j] > 0, (raw_minus_med[j] + s_kms[j] - dmed[j] - (V0 + dV0)) * 1e3, np.nan)
    need = sorted(set(G["Fe II"]) if target == "group" else set(j for t in TR for j in t["win"]))   # only the columns the target uses
    F1n = {}
    for j in need:
        F1n[j] = F1v[:, j].astype(np.float64) - dV0 * 1e3
        if j in shifts: F1n[j] = np.where(W[:, j] > 0, (raw_minus_med[j] + s_kms[j] - dmed[j] - (V0 + dV0)) * 1e3, np.nan)
    return form(target, F1n)
def job(a):
    target, clock, k, A, ph0 = a; y0 = inject(target, clock, k, A, ph0); g = np.isfinite(y0)
    t, y = FL.cleaned(T[g], y0[g])
    if clock == "pmode":
        PH = FL.golf_phase_cached(t, False); s = np.isfinite(PH); r = dict(FL.pm_fold(y[s], PH[s], [k])); p = r.get(k, 1.0)
    else:
        p = float(FL.spec_tests(y, FL.phases(t, False)[clock], np.array([k]))[0])
    return (target, clock, k, A), p
if __name__ == "__main__":
    ks = FL.ks_for("carr"); sweep = []
    for kt in np.geomspace(ks[0], ks[-1], 8):
        for d in sorted(range(-10, 11), key=abs):
            kk = int(round(kt)) + d; f = kk * FL.RATE["carr"]
            if ks[0] <= kk <= ks[-1] and not FL.daynotch(np.array([f]))[0] and kk not in sweep: sweep.append(kk); break
    reg = [("carr", 1000), ("carr", 300), ("pmode", 4)]
    rng = np.random.default_rng(20261009)
    jobs = [(tg, c, k, A, rng.uniform(0, 2 * np.pi)) for tg in ("group",) for c, k in reg + [("carr", s) for s in sweep if s not in (1000, 300)]
            for A in AMPS for _ in range(NPH)]
    with Pool(NP) as pool: R = pool.map(job, jobs, chunksize=2)
    agg = {}
    for key, p in R: agg.setdefault(key, []).append(p)
    with open(OUT, "w") as f:
        f.write(f"D8 registered injections; threshold {THR:.2e}; line target = window {J_LINE} (Fe I, robust scatter {sc[J_LINE]:.1f} m/s/exposure, "
                f"median over lines {np.median(sc):.1f}); group = Fe II ({len(G['Fe II'])} windows); alpha = {sum(len(t['win']) for t in TR)} windows of 21 transitions\n")
        for tg in ("group",):
            for c, k in reg + [("carr", s) for s in sweep if s not in (1000, 300)]:
                per = (24 / (k * FL.RATE[c]) if c != "pmode" else None)
                rec = [sum(p < THR for p in agg[(tg, c, k, A)]) for A in AMPS]
                lim = next((A for A, r in zip(AMPS, rec) if r == NPH), None)
                f.write(f"  {tg:5s} {c:5s} k={k:5d} {('%.2f h' % per) if per else 'p-mode':8s} recovered {'/'.join(map(str, rec))} of {NPH} at {AMPS} m/s -> limit {lim} m/s\n")
    print(open(OUT).read())
