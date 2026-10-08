#!/usr/bin/env python3
"""Sensitivity of the ROTATION-RATE SCAN (RATE_SCAN_PREREG.txt, SENSITIVITY section): a sine injected into the RAW series
(before the pipeline's cleaning and the Amendment-1 clip), at 4 frequencies per band; U = a fixed-frequency line, S = an
Earth-view synodic signal at P = 28 d (phase f (t + 28 delta(t))); 5 random phases per amplitude; recovered = U: p_U < thr;
S: p_S(P=28) < thr AND <= 1e-3 x p_U AND <= 1e-3 x the minimum of the 20 controls (all at the nearest test frequency).
The ladder stops one half-decade after the first amplitude recovered 5/5.  Usage: rate_inject.py DATASET [NPROC]"""
import os, sys, math, numpy as np
from multiprocessing import Pool
DS = sys.argv[1]; NPROC = int(sys.argv[2]) if len(sys.argv) > 2 else 12; H = os.path.expanduser("~")
sys.argv = ["rate_scan_a1.py", DS, "/dev/null"]; sys.path.insert(0, f"{H}/blind"); import rate_scan_a1 as RS
THR = 7.30e-9 if DS in ("aia16", "hmi16") else 4.80e-9
EPS = [float(e) for e in os.environ["RI_EPS"].split(",")] if "RI_EPS" in os.environ else [1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2]
if DS in ("aia16", "hmi16"):
    npz = f"{H}/sdo/comb1700_all.npz" if DS == "aia16" else f"{H}/sdo/combhmiM_all.npz"
    src = open(f"{H}/blind/fold_disc16_checks5_B3.py").read(); src = src[:src.index("allres = {c: [tests(c, s) for s in SC] for c in RATE}")]
    G = {"__name__": "ri"}; sys.argv = ["x", npz]; exec(compile(src, "disc16[defs]", "exec"), G)
    T, X0 = G["t"], G["x0"]; D = RS.delta_of(T, G["phic"]); KIND = "orbit"
    FREQ = {"lo": [0.31, 0.45, 0.62, 0.85], "hi": [1.53, 3.71, 8.37, 15.88]}
    def series(inj):
        xr = G["orbfit"](X0 + inj); return {"lo": (T, xr - G["runmean"](T, xr, 10.0)), "hi": (T, xr - G["runmean"](T, xr, 1.0))}
else:
    q = int(DS.split(":")[1]); sys.argv = ["fold_radio_aud.py", f"{H}/radio/norp1min.npz", "1"]; import fold_radio_aud as R
    Z = np.load(f"{H}/radio/norp1min.npz"); T, V = Z[f"t{q}"], Z[f"v{q}"].astype(float); S0 = Z[f"s{q}"] if f"s{q}" in Z.files else np.zeros(len(T), int)
    D = RS.delta_of(T, RS.carr_phase(T)); KIND = "day"; FREQ = {"hi": [3.41, 6.33, 10.62, 17.29]}
    def series(inj):
        t, v, s, y, _ = R.cleaned(T, V + inj, S0); return {"hi": (t, y)}
BAND = {"lo": (1 / 3.5, 1.0 - 1e-9), "hi": (1.0 if DS in ("aia16", "hmi16") else 3.0, 18.75)}
SHIFTS = np.random.default_rng(77).uniform(30, 335, 20)
def at(fgrid, p, f0): return p[int(np.argmin(np.abs(fgrid - f0)))]
def job(a):
    model, b, f0 = a; out = {}; rr = np.random.default_rng(int(f0 * 1000) + (7 if model == "S" else 0)); nok = 0
    for eps in EPS:
        hits = 0
        for _ in range(5):
            ph = rr.uniform(0, 2 * np.pi); tau = T if model == "U" else T + 28.0 * D
            tb, yb = series(eps * np.sin(2 * np.pi * f0 * tau + ph))[b]; m = RS.clip(tb, yb); tb, yb = tb[m], yb[m]
            db = np.interp(tb, T, D); lo, hi = BAND[b]
            fU, pU = RS.scan_one(tb, yb, db, lo, hi, KIND); u = at(fU, pU, f0)
            if model == "U": hits += u < THR; continue
            fS, pS = RS.scan_one(tb, yb, db, lo, hi, KIND, 28.0); s_ = at(fS, pS, f0)
            if s_ >= THR or s_ > 1e-3 * u: continue
            c = min(at(*RS.scan_one(tb, yb, db, lo, hi, KIND, 27.2753, sh), f0) for sh in SHIFTS)
            hits += s_ <= 1e-3 * c
        out[eps] = hits; nok += hits == 5
        if nok >= 2: break
    return model, b, f0, out
if __name__ == "__main__":
    jobs = [(m, b, f) for m in ("U", "S") for b, fs in FREQ.items() for f in fs if "RI_FREQ" not in os.environ or f"{f:.2f}" in os.environ["RI_FREQ"].split(",")]
    with Pool(NPROC) as pool: res = pool.map(job, jobs)
    for model, b, f0, out in res:
        full = [e for e, h in out.items() if h == 5]
        print(f"SENS {DS} {model} f {f0:.2f} c/d ({24/f0:.2f} h): " + ", ".join(f"{e:.0e}:{h}/5" for e, h in out.items())
              + f"  -> smallest 5/5: {min(full):.0e}" if full else f"SENS {DS} {model} f {f0:.2f}: not reached", flush=True)
