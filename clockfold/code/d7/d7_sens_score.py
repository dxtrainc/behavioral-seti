#!/usr/bin/env python3
"""D7 SENSITIVITY scorer (CPU): for one injected key in a prepared directory, the registered statistic at the injected test,
computed with the engines' own geometry: CLOCK carr -> d7_fold2 (true clock + 40 wrong rates, line mask); CLOCK pmode -> d7_pmode
(Test 20 fold, 1-h detrend). Prints one JSON line: p at (CLOCK, K), strongest masking wrong-rate line p there, masked?, rule 2 /
family verdicts, the key's counted minimum on that clock. Usage: d7_sens_score.py PREP KEYS IDX CLOCK K [engine args, e.g. --c7 FILE --c7seg SEG]"""
import sys, os, json, numpy as np
PREP, KEYS, IDX, CLOCK, KH = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4], int(sys.argv[5]); EXTRA = sys.argv[6:]   # passed to the engine setup (D7b: --c7 FILE --c7seg SEG)   # KH: not K (the engine setup deletes K)
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
out = dict(prep=PREP, key=IDX, clock=CLOCK, k=KH)
if CLOCK == "pmode":
    sys.argv = ["d7_pmode.py", PREP, KEYS, "/tmp/d7sens_unused", "--cpu"]; import d7_pmode as PM
    W = np.load(KEYS)["W"][IDX:IDX + 1].astype(np.float32); S = PM.despread(W).astype(np.float32)[:, PM.V]; S = PM.detrend(S)
    Pt, rk1, fam = PM.fold(S, PM.GEOM[0], fam=True); Pw = np.stack([PM.fold(S, PM.GEOM[j])[0] for j in range(1, PM.NW + 1)], 1)
    i = KH - 1; L = min([float(Pw[0, j, ii]) for j, ii in PM.MAP_T[i]] or [np.inf]); cnt = PM.GEOM[0]["cnt"]
    out.update(p=float(Pt[0, i]), line=L, masked=bool(L < PM.LINE_P), family=float(fam[0, i]),
               counted_min=float(np.min(np.where(cnt & ~np.array([min([Pw[0, j, ii] for j, ii in PM.MAP_T[q]] or [np.inf]) < PM.LINE_P for q in range(PM.NK)]), Pt[0], np.inf))))
else:
    src = open(f"{here}/d7_fold2.py").read(); sys.argv = ["d7_fold2.py", PREP, KEYS, "/tmp/d7sens_unused", "--cpu"] + EXTRA
    exec(src[:src.index("\nt0 = time.time()\n")])
    S = despread(Wall[IDX:IDX + 1]); g0 = GEOM[(CLOCK, 0)]; i0 = int(np.flatnonzero(g0["ks"] == KH)[0]); Pt = fold_p(S, g0)
    Pw = [fold_p(S, GEOM[(CLOCK, j + 1)]) for j in range(NW)]
    Lv = np.full(Pt.shape, np.inf)
    for j in range(NW): Lv = np.minimum(Lv, take(Pw[j], MAPS[(CLOCK, "true")][j]))
    fam = np.full(Pt.shape, np.inf)
    for mp_ in MAPS[(CLOCK, "fam")]: fam = np.minimum(fam, take(Pt, mp_))
    mask = Lv < LINE_P; cnt = g0["cnt"][None] & ~mask
    out.update(p=float(Pt[0, i0]), line=float(Lv[0, i0]), masked=bool(mask[0, i0]), notched=bool(~g0["cnt"][i0]), family=float(fam[0, i0]),
               counted_min=float(np.where(cnt, Pt, np.inf).min()))
out["rule2"] = bool(out["masked"] and out["p"] <= 1e-3 * out["line"]); out["fam_ok"] = bool(out["family"] < 1e-4)
print(json.dumps(out))
