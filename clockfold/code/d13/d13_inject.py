#!/usr/bin/env python3
"""D13 registered injections (D13_PREREG.txt SENSITIVITY + Amendment 1). The D8 injection code (d8_inject.py) on the D13
series directory (line-major, memory-mapped), threshold 1.58e-10 (the registered final threshold of the D13 run).
VELOCITY: square waves on the RAW per-exposure velocities (before V0 and cleaning) of (i) one Fe I line at the median
per-line precision, (ii) every Fe II window, (iii) the alpha pattern (largest |shift| = A); A = 0.1 .. 30 m/s.
DEPTH (Amendment 1): rd -> rd x (1 + A s) on the RAW relative depth (before D0 and cleaning), into (i) one Fe I line at the
median depth precision, (ii) every Fe II window, (iii) the Fe I - Fe II contrast (injected into Fe II only); A = 1e-5 .. 1e-2.
Clocks: Carrington k = 1000, 300, GOLF p-mode k = 4; Carrington sweep (8 bits, 20 min - 4 h) for the line and group targets.
5 random phases; recovered = p at the injected clock/harmonic below the threshold. V0/D0, each injected line's median and the
target series are recomputed exactly as n13_series_big.py / fold_d13.py form them. CPU. Usage: d13_inject.py SERDIR OUT.txt NPROC"""
import os, sys, json, numpy as np
os.environ.setdefault("OMP_NUM_THREADS", "1")
from multiprocessing import Pool
SER, OUT, NP = sys.argv[1], sys.argv[2], int(sys.argv[3])
sys.path.insert(0, os.path.expanduser("~/d8")); import d8_foldlib as FL
THR = 1.58e-10; NPH = 5
AV = [0.1, 0.3, 1.0, 3.0, 10.0, 30.0]; AD = [1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2]
T = np.load(f"{SER}/t.npy"); FV = np.load(f"{SER}/F1vT.npy", mmap_mode="r"); FD = np.load(f"{SER}/F1dT.npy", mmap_mode="r")
WT = np.load(f"{SER}/WT.npy", mmap_mode="r"); M = np.load(f"{SER}/meta.npz"); DEF = json.load(open(f"{SER}/defs.json"))
V0, D0, flag, z, ion = M["V0"], M["D0"], M["flag"], M["z"], M["ion"]; MR = np.load(f"{SER}/mr.npy"); NL = FV.shape[0]
G, AL = DEF["groups"], DEF["alpha"]; TR = AL["transitions"]; CMS = 2.99792458e8
WS = np.zeros(len(T))
for c in range(0, NL, 64): WS += np.asarray(WT[c:c + 64], float).sum(0)
def rsc(X):                                                                    # robust per-line scatter, line-major
    out = np.empty(NL)
    for c in range(0, NL, 64):
        x = np.asarray(X[c:c + 64], float); out[c:c + 64] = 1.4826 * np.nanmedian(np.abs(x - np.nanmedian(x, 1)[:, None]), 1)
    return out
scv, scd = rsc(FV), rsc(FD)
fe1 = np.flatnonzero((flag == "UNIQUE") & (z == 26) & (ion == 0))
JV = int(fe1[np.argmin(np.abs(scv[fe1] - np.nanmedian(scv)))]); JD = int(fe1[np.argmin(np.abs(scd[fe1] - np.nanmedian(scd)))])
FE2, FE1 = list(G["Fe II"]), list(G["Fe I"]); AW = sorted(set(j for t in TR for j in t["win"]))
NEED = sorted(set([JV, JD] + FE2 + AW))
CV = {j: np.asarray(FV[j], float) for j in NEED}; CD = {j: np.asarray(FD[j], float) for j in NEED}; CW = {j: np.asarray(WT[j], float) for j in NEED}
def gm(cols, X):
    acc = np.zeros(len(T)); s = np.zeros(len(T))
    for j in cols:
        x, w = X[j], CW[j]; ok = np.isfinite(x) & (w > 0); acc += np.where(ok, w * x, 0); s += np.where(ok, w, 0)
    return np.where(s > 0, acc / np.maximum(s, 1e-30), np.nan)
def gm_mmap(cols, X):
    acc = np.zeros(len(T)); s = np.zeros(len(T)); cols = sorted(cols)
    for i in range(0, len(cols), 64):
        m = cols[i:i + 64]; x = np.asarray(X[m], float); w = np.asarray(WT[m], float); ok = np.isfinite(x) & (w > 0)
        acc += np.where(ok, w * x, 0).sum(0); s += np.where(ok, w, 0).sum(0)
    return np.where(s > 0, acc / np.maximum(s, 1e-30), np.nan)
GFE1D = gm_mmap(FE1, FD)                                       # Fe I depth group, un-injected (contrast: shifts by -dD0 only)
FL.golf_init(); B_ALL = FL.phases(T, False); PH_ALL = FL.golf_phase_cached(T, False)
qs = np.array([t["q"] / (1e8 / t["lam"]) for t in TR])
def sqw(x): return np.where(np.sin(x) >= 0, 1.0, -1.0)
def gate(clock, k, ph0):
    g = sqw(2 * np.pi * (PH_ALL / k if clock == "pmode" else k * B_ALL[clock]) + ph0); return np.where(np.isfinite(g), g, 0.0)
def vel_series(target, clock, k, A, ph0):
    g = gate(clock, k, ph0)
    if target == "line": sh = {JV: A}
    elif target == "group": sh = {j: A for j in FE2}
    else:
        X = A / (2 * CMS * np.max(np.abs(qs))); sh = {}
        for t, qo in zip(TR, qs):
            for j in t["win"]: sh[j] = -2 * CMS * X * qo
    rmm = {j: CV[j] / 1e3 + V0 for j in sh}; s = {j: sh[j] * g / 1e3 for j in sh}
    dmed = {j: np.nanmedian(rmm[j] + s[j]) for j in sh}
    dV0 = sum(np.where(CW[j] > 0, CW[j] * (s[j] - dmed[j]), 0.0) for j in sh) / np.maximum(WS, 1e-30)
    new = lambda j: np.where(CW[j] > 0, (rmm[j] + s[j] - dmed[j] - (V0 + dV0)) * 1e3, np.nan)
    if target == "line": return new(JV)
    cols = FE2 if target == "group" else AW
    F = {j: (new(j) if j in sh else CV[j] - dV0 * 1e3) for j in cols}
    if target == "group": return gm(FE2, F)
    def tr(i):
        acc = np.zeros(len(T)); sw = np.zeros(len(T))
        for j in TR[i]["win"]:
            x, w = F[j], CW[j]; ok = np.isfinite(x) & (w > 0); acc += np.where(ok, w * x, 0); sw += np.where(ok, w, 0)
        return np.where(sw > 0, acc / np.maximum(sw, 1e-30), np.nan), np.where(sw > 0, 1e6 / np.maximum(sw, 1e-30), np.nan)
    num = np.zeros(len(T)); den = np.zeros(len(T))
    for p in AL["pairs"]:
        a, b = TR[p["a"]], TR[p["b"]]; va, sa = tr(p["a"]); vb, sb = tr(p["b"])
        K = -2 * CMS * (a["q"] / (1e8 / a["lam"]) - b["q"] / (1e8 / b["lam"])); d = va - vb; var = sa + sb; ok = np.isfinite(d) & np.isfinite(var)
        num += np.where(ok, d * K / var, 0); den += np.where(ok, K * K / var, 0)
    return np.where(den > 0, num / np.maximum(den, 1e-300) * 1e9, np.nan)
def dep_series(target, clock, k, A, ph0):
    g = gate(clock, k, ph0); inj = [JD] if target == "line" else FE2
    rmm = {j: CD[j] + D0 for j in inj}                                   # rd - mr (exactly, where defined)
    dl = {j: (rmm[j] + MR[j]) * A * g for j in inj}                       # rd x (1 + A s) - rd
    dmed = {j: np.nanmedian(rmm[j] + dl[j]) for j in inj}
    dD0 = sum(np.where((CW[j] > 0) & np.isfinite(rmm[j]), CW[j] * (dl[j] - dmed[j]), 0.0) for j in inj) / np.maximum(WS, 1e-30)
    new = lambda j: np.where((CW[j] > 0) & np.isfinite(rmm[j]), rmm[j] + dl[j] - dmed[j] - (D0 + dD0), np.nan)
    if target == "line": return new(JD)
    g2 = gm(FE2, {j: new(j) for j in FE2})
    if target == "group": return g2
    return (GFE1D - dD0) - g2                                             # contrast Fe I - Fe II (Fe I only moves by -dD0)
def job(a):
    kind, target, clock, k, A, ph0 = a
    y0 = (vel_series if kind == "v" else dep_series)(target, clock, k, A, ph0); g = np.isfinite(y0)
    t, y = FL.cleaned(T[g], y0[g])
    if clock == "pmode":
        PH = FL.golf_phase_cached(t, False); s = np.isfinite(PH); p = dict(FL.pm_fold(y[s], PH[s], [k])).get(k, 1.0)
    else: p = float(FL.spec_tests(y, FL.phases(t, False)[clock], np.array([k]))[0])
    return (kind, target, clock, k, A), p
if __name__ == "__main__":
    ks = FL.ks_for("carr"); sweep = []
    for kt in np.geomspace(ks[0], ks[-1], 8):
        for d in sorted(range(-10, 11), key=abs):
            kk = int(round(kt)) + d; f = kk * FL.RATE["carr"]
            if ks[0] <= kk <= ks[-1] and not FL.daynotch(np.array([f]))[0] and kk not in sweep: sweep.append(kk); break
    reg = [("carr", 1000), ("carr", 300), ("pmode", 4)]; sw = [("carr", s) for s in sweep if s not in (1000, 300)]
    PLAN = [("v", "line", reg + sw, AV), ("v", "group", reg + sw, AV), ("v", "alpha", reg + sw, AV),
            ("d", "line", reg + sw, AD), ("d", "group", reg + sw, AD), ("d", "contrast", reg, AD)]
    rng = np.random.default_rng(20261014); jobs = []
    for kind, tg, clocks, amps in PLAN:
        for c, k in clocks:
            for A in amps:
                for _ in range(NPH): jobs.append((kind, tg, c, k, A, rng.uniform(0, 2 * np.pi)))
    print(f"{len(jobs)} injection folds; line V {JV} (scatter {scv[JV]:.1f} m/s, median {np.nanmedian(scv):.1f}); line D {JD} "
          f"(scatter {scd[JD]:.4f}, median {np.nanmedian(scd):.4f})", flush=True)
    with Pool(NP) as pool: R = pool.map(job, jobs, chunksize=1)
    agg = {}
    for key, p in R: agg.setdefault(key, []).append(p)
    with open(OUT, "w") as f:
        f.write(f"D13 registered injections; threshold {THR:.2e}; 5 phases each; recovered = p < threshold at the injected test\n"
                f"VELOCITY line = window {JV} (Fe I, robust scatter {scv[JV]:.1f} m/s/exposure, median over lines {np.nanmedian(scv):.1f}); "
                f"group = Fe II ({len(FE2)} windows); alpha = {len(AW)} windows of {len(TR)} transitions, {len(AL['pairs'])} pairs\n"
                f"DEPTH line = window {JD} (Fe I, robust relative-depth scatter {scd[JD]:.4f}/exposure, median {np.nanmedian(scd):.4f}); "
                f"group = Fe II; contrast = Fe I - Fe II (injected into Fe II); amplitude = fraction of the line depth\n")
        for kind, tg, clocks, amps in PLAN:
            for c, k in clocks:
                per = (24 / (k * FL.RATE[c]) if c != "pmode" else None)
                rec = [sum(p < THR for p in agg[(kind, tg, c, k, A)]) for A in amps]
                lim = next((A for A, r in zip(amps, rec) if r == NPH), None)
                f.write(f"  {'vel' if kind == 'v' else 'dep'} {tg:8s} {c:5s} k={k:5d} {('%.2f h' % per) if per else 'p-mode':8s} "
                        f"recovered {'/'.join(map(str, rec))} of {NPH} at {amps} -> limit {lim}\n")
    print(open(OUT).read())
