#!/usr/bin/env python3
"""D13 fold (fold_d8.py with the D13 memory-mapped data layer; see the note at the data load). D8 fold, one PART of the series list (D8_PREREG.txt). Items, in a fixed order:
  counted:  F1v/F1d per line window, F2v/F2d per group, F2cv/F2cd per neutral-ion contrast, F3pair per alpha pair, F3alpha
  control:  CTv/CTd per echelle order and depth decile;   perm: PMv/PMd, 200 random look-alike groups per F2 group
Per item: series -> Test 12 cleaning -> six rotation clocks x (true + 40 wrong rates) by the Test 12 statistic, and the GOLF
p-mode clock (k = 2..22, k = 1 reported) -> compact results: counted true-clock tests (after day notch and wrong-clock line
masks), masked true tests with p < 1e-4 and their masking line, per-wrong-clock leave-one-out minima. No injections here.
Usage: fold_d8.py SERIES.npz OUTDIR PART NPARTS NPROC [--dry]"""
import os, sys, json, time, pickle, numpy as np
os.environ.setdefault("OMP_NUM_THREADS", "1")
from multiprocessing import Pool
SER, OUTD, PART, NPARTS, NPROC = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]); DRY = "--dry" in sys.argv
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
if os.environ.get("D8_GPU") == "1": import d8_foldlib_gpu as FL           # same maths on the GPU (validated: max |dlog10 p| 1e-14)
else: import d8_foldlib as FL
# D13 data layer (2026-10-14): SER is a DIRECTORY written by n13_series.py - t.npy, defs.json and LINE-MAJOR float32 arrays
# F1vT/F1dT/WT (lines x exposures), memory-mapped, so a forked worker reads only the lines an item needs (the full arrays are
# ~5 GB each). Group means are accumulated in slices of 64 lines. Everything downstream of series() is unchanged from D8.
T = np.load(f"{SER}/t.npy"); F1v = np.load(f"{SER}/F1vT.npy", mmap_mode="r"); F1d = np.load(f"{SER}/F1dT.npy", mmap_mode="r")
W = np.load(f"{SER}/WT.npy", mmap_mode="r"); DEF = json.load(open(f"{SER}/defs.json")); NL = F1v.shape[0]
G, CON, CTL, PERM, AL = DEF["groups"], DEF["contrasts"], DEF["controls"], DEF["perm"], DEF["alpha"]
TG, PHM, GAP = None, None, None
def items():
    it = []
    for j in range(NL): it += [("F1v", j), ("F1d", j)]
    for g in G: it += [("F2v", g), ("F2d", g)]
    for c in CON: it += [("F2cv", c[0]), ("F2cd", c[0])]
    for p in AL["pairs"]: it.append(("F3pair", p["pair"]))
    it.append(("F3alpha", 0))
    for c in CTL: it += [("CTv", c), ("CTd", c)]
    for g in G:
        for r in range(200): it += [("PMv", f"{g}|{r}"), ("PMd", f"{g}|{r}")]
    return it
def _acc(X, mem):
    acc = np.zeros(len(T)); s = np.zeros(len(T)); mem = list(mem)
    for i in range(0, len(mem), 64):
        m = sorted(mem[i:i + 64]); w = np.asarray(W[m], float); x = np.asarray(X[m], float); ok = np.isfinite(x) & (w > 0)
        s += np.where(ok, w, 0).sum(0); acc += np.where(ok, w * x, 0).sum(0)
    return acc, s
def gmean(X, mem):
    acc, s = _acc(X, mem); return np.where(s > 0, acc / np.maximum(s, 1e-30), np.nan)
def trans(i):
    acc, s = _acc(F1v, AL["transitions"][i]["win"]); v = np.where(s > 0, acc / np.maximum(s, 1e-30), np.nan)
    return v, np.where(s > 0, 1e6 / np.maximum(s, 1e-30), np.nan)                    # m/s, variance (m/s)^2
def series(kind, key):
    if kind in ("F1v", "F1d"): return np.asarray((F1v if kind == "F1v" else F1d)[key], float)
    if kind in ("F2v", "F2d", "CTv", "CTd"):
        mem = G[key] if kind.startswith("F2") else CTL[key]; return gmean(F1v if kind.endswith("v") else F1d, mem)
    if kind in ("F2cv", "F2cd"):
        c = [x for x in CON if x[0] == key][0]; X = F1v if kind == "F2cv" else F1d; return gmean(X, G[c[1]]) - gmean(X, G[c[2]])
    if kind in ("PMv", "PMd"):
        g, r = key.split("|"); return gmean(F1v if kind == "PMv" else F1d, PERM[g][int(r)])
    if kind == "F3pair":
        p = [x for x in AL["pairs"] if x["pair"] == key][0]; va, _ = trans(p["a"]); vb, _ = trans(p["b"]); return va - vb
    if kind == "F3alpha":
        num = np.zeros(len(T)); den = np.zeros(len(T)); cms = 2.99792458e8
        for p in AL["pairs"]:
            a, b = AL["transitions"][p["a"]], AL["transitions"][p["b"]]; va, sa = trans(p["a"]); vb, sb = trans(p["b"])
            K = -2 * cms * (a["q"] / (1e8 / a["lam"]) - b["q"] / (1e8 / b["lam"])); d = va - vb; var = sa + sb; ok = np.isfinite(d) & np.isfinite(var)
            num += np.where(ok, d * K / var, 0); den += np.where(ok, K * K / var, 0)
        return np.where(den > 0, num / np.maximum(den, 1e-300) * 1e9, np.nan)       # delta-alpha/alpha, ppb
def job(item):
    t0 = time.time(); kind, key = item; v = series(kind, key); g = np.isfinite(v)
    t, y = FL.cleaned(T[g], v[g])
    if len(t) < 1000: return item, None
    B = FL.phases(t, DRY); span = float(t[-1] - t[0]); tol = 2.0 / span
    rot = {}
    for c in FL.RATE:
        ks = FL.ks_for(c); rot[c] = (ks, [FL.spec_tests(y, B[c] * sc, ks) for sc in FL.SC])
    # wrong-clock lines (frequency, p, wrong-clock index) for the line mask
    LF, LP_, LS = [], [], []
    for c, (ks, pl) in rot.items():
        for si in range(1, len(FL.SC)):
            sel = pl[si] < 1e-4; LF += list(ks[sel] * FL.SC[si] * FL.RATE[c]); LP_ += list(pl[si][sel]); LS += [si] * int(sel.sum())
    LF, LP_, LS = np.array(LF), np.array(LP_), np.array(LS)
    def counted(si, excl):
        out = []
        for ci, c in enumerate(FL.RATE):
            ks, pl = rot[c]; fr = ks * FL.SC[si] * FL.RATE[c]; Lm = LF[LS != excl] if excl else LF
            bad = FL.daynotch(fr) | ((np.min(np.abs(Lm[:, None] - fr[None, :]), 0) < tol) if len(Lm) else False)
            out.append((ci, ks[~bad], pl[si][~bad], fr[~bad]))
        return out
    true = counted(0, None)
    masked = []
    for ci, c in enumerate(FL.RATE):
        ks, pl = rot[c]; fr = ks * FL.RATE[c]
        for k, p, f in zip(ks, pl[0], fr):
            if p >= 1e-4 or FL.daynotch(np.array([f]))[0] or not len(LF): continue
            near = np.abs(LF - f) < tol
            if near.any(): masked.append((ci, int(k), float(p), float(f), float(LP_[near].min())))
    wmin = np.array([min([float(x[2].min()) for x in counted(si, si) if len(x[2])] + [1.0]) for si in range(1, len(FL.SC))])
    # p-mode clock
    PH = FL.golf_phase_cached(t, DRY); pm = None
    s = np.isfinite(PH)
    if s.sum() >= 1000:
        res = [dict(FL.pm_fold(y[s], PH[s] * (1 + d), FL.KS_PM)) for d in [0.0] + list(FL.DELTAS)]
        pm = res
    if hasattr(FL, "gpu_release"): FL.gpu_release()                      # GPU: return cached memory after every item
    return item, dict(n=len(t), span=span, true=[(ci, k.astype(np.int32), p.astype(np.float32), f.astype(np.float32)) for ci, k, p, f in true],
                      masked=masked, wmin=wmin.astype(np.float32), pm=pm, secs=time.time() - t0)
if __name__ == "__main__":
    FL.golf_init()
    IT = items(); mine = IT[PART::NPARTS]; os.makedirs(OUTD, exist_ok=True)
    print(f"{SER}: {len(IT)} items, part {PART}/{NPARTS}: {len(mine)}; dry={DRY}", flush=True)
    out = {}; t0 = time.time()
    with Pool(NPROC) as pool:
        for i, (it, r) in enumerate(pool.imap_unordered(job, mine, chunksize=1)):
            out[it] = r
            if (i + 1) % 200 == 0: print(f"  {i+1}/{len(mine)} items, {time.time()-t0:.0f} s", flush=True)
    pickle.dump(out, open(f"{OUTD}/part{PART:02d}of{NPARTS:02d}.pkl", "wb"))
    print(f"DONE part {PART}: {len(out)} items in {time.time()-t0:.0f} s", flush=True)
