#!/usr/bin/env python3
"""D13 (NEID): the D8 series builder with NEID file names (start + 27.5 s), one good row per file.
D8 series (D8_PREREG.txt, SERIES). From nights_full only: per exposure, common modes V0 (velocity) and D0 (relative depth)
= error-weighted means over all lines of (x - that line's median); F1 differential series per line window; group, alpha,
control and permutation-group DEFINITIONS (index lists; group series are formed in the fold as weighted means of F1).
Time = UTC mid-exposure (from the file name + 150 s), days since 2010-01-01.  -> OUT.npz
Usage: d8_series.py NIGHTS_DIR LINES.npz IDS.npz ALPHA_MATCH.json OUT.npz"""
import sys, os, glob, json, datetime as dt, numpy as np
ND, LP, IP, AP, OUT = sys.argv[1:6]
fs = sorted(glob.glob(f"{ND}/*.npz") + glob.glob(f"{ND}/*/*.npz")); E2010 = dt.datetime(2010, 1, 1)
T, V, EV, RD = [], [], [], []
# --- D13 big-archive version (2026-10-14): the same arithmetic as the D8 builder, but two passes into preallocated float32
# arrays and column slices, so the full NEID archive (~3e5 x 4204) fits in ~40 GB (the float64 in-memory version was OOM).
EXCL = set(open(os.environ["N13_EXCLUDE"]).read().split()) if os.environ.get("N13_EXCLUDE") else set()
sel = []                                                                         # pass 1: which rows, in file order
seen = set()
for f in fs:
    z = np.load(f); good = np.isfinite(z["bjd"]) & (np.isfinite(z["v"]).mean(1) >= 0.5) & (z["snr50"] >= 150)   # D13_PREREG selection
    for k, name in enumerate(z["files"]):
        name = str(name)
        if not good[k] or name in seen: continue
        seen.add(name); d = dt.datetime.strptime(name[7:22], "%Y%m%dT%H%M%S") + dt.timedelta(seconds=27.5)   # start + EXPTIME/2
        if d.date().isoformat() in EXCL: continue                              # D13 Amendment 2: calibration-failure days
        sel.append((f, k, (d - E2010).total_seconds() / 86400.0))
T = np.array([x[2] for x in sel]); o = np.argsort(T); T = T[o]; pos = np.empty(len(o), np.int64); pos[o] = np.arange(len(o))
N = len(T); NLW = np.load(sel[0][0])["v"].shape[1]
V = np.empty((N, NLW), np.float32); EV = np.empty((N, NLW), np.float32); RD = np.empty((N, NLW), np.float32)
byfile = {}
for i, (f, k, _) in enumerate(sel): byfile.setdefault(f, []).append((k, pos[i]))
for f, lst in byfile.items():                                                     # pass 2: fill, already time-sorted
    z = np.load(f); ks = [k for k, _ in lst]; ps = [p for _, p in lst]
    V[ps] = z["v"][ks]; EV[ps] = z["ev"][ks]; RD[ps] = z["rdepth"][ks]
print(f"loaded {N} x {NLW}", flush=True)
CS = 128; mv = np.empty(NLW); mr = np.empty(NLW)
def wcol(c0, c1):
    v = V[:, c0:c1].astype(np.float64); e = EV[:, c0:c1].astype(np.float64)
    return v, np.where(np.isfinite(e) & (e > 0) & np.isfinite(v), 1.0 / e**2, 0.0)
for c0 in range(0, NLW, CS):
    c1 = min(c0 + CS, NLW); mv[c0:c1] = np.nanmedian(V[:, c0:c1].astype(np.float64), 0); mr[c0:c1] = np.nanmedian(RD[:, c0:c1].astype(np.float64), 0)
sW = np.zeros(N); sV = np.zeros(N); sR = np.zeros(N)
for c0 in range(0, NLW, CS):
    c1 = min(c0 + CS, NLW); v, w = wcol(c0, c1); r = RD[:, c0:c1].astype(np.float64)
    sW += w.sum(1); sV += (w * np.where(w > 0, v - mv[c0:c1], 0.0)).sum(1)
    sR += (w * np.where((w > 0) & np.isfinite(r), r - mr[c0:c1], 0.0)).sum(1)
V0 = sV / np.maximum(sW, 1e-30); D0 = sR / np.maximum(sW, 1e-30)
BIG = not OUT.endswith(".npz")
if BIG:
    os.makedirs(OUT, exist_ok=True); from numpy.lib.format import open_memmap
    F1v = open_memmap(f"{OUT}/F1vT.npy", "w+", np.float32, (NLW, N)); F1d = open_memmap(f"{OUT}/F1dT.npy", "w+", np.float32, (NLW, N))
    WT = open_memmap(f"{OUT}/WT.npy", "w+", np.float32, (NLW, N))
else:
    F1v = np.empty((NLW, N), np.float32); F1d = np.empty((NLW, N), np.float32); WT = np.empty((NLW, N), np.float32)
fin = 0
for c0 in range(0, NLW, CS):
    c1 = min(c0 + CS, NLW); v, w = wcol(c0, c1); r = RD[:, c0:c1].astype(np.float64)
    F1v[c0:c1] = np.where(w > 0, (v - mv[c0:c1] - V0[:, None]) * 1e3, np.nan).T          # m/s
    F1d[c0:c1] = np.where((w > 0) & np.isfinite(r), r - mr[c0:c1] - D0[:, None], np.nan).T
    WT[c0:c1] = w.T; fin += np.isfinite(F1v[c0:c1]).sum()
del V, EV, RD
L = np.load(LP); I = np.load(IP); NL = len(L["order"]); order, depth = L["order"], L["depth"]
z, ion, flag = I["z"], I["ion"], I["flag"]
SYM = {1: "H", 6: "C", 7: "N", 8: "O", 11: "Na", 12: "Mg", 13: "Al", 14: "Si", 16: "S", 19: "K", 20: "Ca", 21: "Sc", 22: "Ti",
       23: "V", 24: "Cr", 25: "Mn", 26: "Fe", 27: "Co", 28: "Ni", 29: "Cu", 30: "Zn", 38: "Sr", 39: "Y", 40: "Zr", 56: "Ba"}
groups = {}
for zz, ii in sorted(set(zip(z[flag == "UNIQUE"], ion[flag == "UNIQUE"]))):
    m = np.flatnonzero((flag == "UNIQUE") & (z == zz) & (ion == ii))
    if len(m) >= 5: groups[f"{SYM[zz]} {'I' if ii == 0 else 'II'}"] = m.tolist()
groups["NONE (molecular/unidentified)"] = np.flatnonzero(flag == "NONE").tolist()
contrasts = [(f"{e} I - {e} II", f"{e} I", f"{e} II") for e in SYM.values() if f"{e} I" in groups and f"{e} II" in groups]
dec = np.minimum((np.argsort(np.argsort(depth)) * 10) // NL, 9)
controls = {f"order {o_}": np.flatnonzero(order == o_).tolist() for o_ in np.unique(order) if (order == o_).sum() >= 5}   # D13: orders with >= 5 windows
controls.update({f"depth decile {d_}": np.flatnonzero(dec == d_).tolist() for d_ in range(10)})
rng = np.random.default_rng(20261009); perm = {}
species_of = {j: (z[j], ion[j]) for j in range(NL)}
for gname, mem in groups.items():
    excl = set((z[j], ion[j]) for j in mem) if not gname.startswith("NONE") else set()
    pool_ok = np.array([(flag[j] != "NONE" if gname.startswith("NONE") else species_of[j] not in excl) for j in range(NL)])
    sets = []
    for r in range(200):
        pick = []
        for j in mem:
            c1 = np.flatnonzero(pool_ok & (dec == dec[j]) & (order == order[j]))
            c2 = c1 if len(c1) else np.flatnonzero(pool_ok & (dec == dec[j]))
            pick.append(int(rng.choice(c2)))
        sets.append(pick)
    perm[gname] = sets
A = json.load(open(AP)); trans = {i: t for i, t in enumerate(A["transitions"])}
alpha = {"pairs": [], "transitions": [{"lam": t["lam"], "q": t["q"], "win": t["win"]} for t in A["transitions"]]}
for p in A["usable_pairs"]:
    mem = [i for i, t in trans.items() if p in t["pairs"]]; alpha["pairs"].append({"pair": p, "a": mem[0], "b": mem[1]})
DEFS = {"groups": groups, "contrasts": contrasts, "controls": controls, "perm": perm, "alpha": alpha}
if not BIG:
    np.savez(OUT, t=T, F1v=F1v.T, F1d=F1d.T, W=WT.T, V0=V0, D0=D0, order=order, depth=depth, wave0=L["wave0"], z=z, ion=ion, flag=flag,
             defs=json.dumps(DEFS))
else:                                                                # D13 full archive: directory, LINE-MAJOR arrays for fold_d13.py
    for X in (F1v, F1d, WT): X.flush()
    np.save(f"{OUT}/t.npy", T); json.dump(DEFS, open(f"{OUT}/defs.json", "w"))
    np.savez(f"{OUT}/meta.npz", V0=V0, D0=D0, order=order, depth=depth, wave0=L["wave0"], z=z, ion=ion, flag=flag)
print(f"{len(T)} exposures {T[0]:.2f}..{T[-1]:.2f} d; {NL} line windows; F1 finite {fin / (N * NLW):.3f}; "
      f"groups {len(groups)} ({', '.join(f'{k} {len(v)}' for k, v in groups.items())}); contrasts {[c[0] for c in contrasts]}; "
      f"controls {len(controls)}; permutation sets {sum(len(v) for v in perm.values())}; alpha pairs {len(alpha['pairs'])}")
print(f"V0 rms {np.std(V0)*1e3:.2f} m/s; D0 rms {np.std(D0):.2e}")
