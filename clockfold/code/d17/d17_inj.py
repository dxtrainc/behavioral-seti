#!/usr/bin/env python3
"""D17 Part B injections (D17_PREREG.txt SENSITIVITY): a 62-bit frame (13-bit Barker + 49 random) and a 405-bit frame,
two-level square bits as DIMMING (0 or -eps per bit), added to the RAW 1-min series of all four channels (a grey screen) before
everything. Scored by the registered harmonic-sum statistic AND by the single-harmonic statistic; the recovery decision is
applied afterwards with the registered run's thresholds (d17_inj_eval.py).
  d17_inj.py b1 OUT.npz NPROC   - clocked to Carrington, P = 1 rotation (m = 1) and rotation / 4 (m = 4)
  d17_inj.py b2 OUT.npz NPROC   - free periods: 5 per frame, log-uniform in [max(20 min, 4 min per bit), 3.5 d], seed fixed
eps 0.3, 1, 3, 10, 30 ppm; 5 random phases (seed fixed). Masks: the 40 wrong clocks' lines from the uninjected data (B1).
d17b.py is imported, never modified: injected arrays are swapped into its data dict."""
import os, sys, math, time, importlib.util, numpy as np
from multiprocessing import Pool
MODE, OUT = sys.argv[1], sys.argv[2]; NPROC = int(sys.argv[3]) if len(sys.argv) > 3 else 20
os.chdir(os.path.expanduser("~/d17")); sys.argv = ["d17b.py", "/dev/null", "1"]
spec = importlib.util.spec_from_file_location("b1", "d17b.py"); b1 = importlib.util.module_from_spec(spec); sys.modules["b1"] = b1; spec.loader.exec_module(b1)
spec2 = importlib.util.spec_from_file_location("b2", "d17b2.py")
EPS = [0.3, 1.0, 3.0, 10.0, 30.0]; FR = {"f62": 62, "f405": 405}
RAW = {q: b1.Z[q].astype(np.float64) for q in b1.SER}; T1 = b1.T1
CARR = None; SCALE = float(os.environ.get("D17_INJSCALE", "1.0"))   # test hook: inject and fold at an UNREGISTERED rate
def inject(phase, frame, eps):
    bits = b1.frame_bits(frame); k = np.floor((phase % 1.0) * len(bits)).astype(np.int64)
    d = -eps * bits[k].astype(np.float64); return {q: RAW[q] + d for q in b1.SER}
def b1_case(args):
    frame, m, eps, ps = args
    ph = CARR * m + np.random.default_rng(1700 + ps).uniform(); Zi = inject(ph, frame, eps); b1.Z = Zi
    best, best1 = 1.0, 1.0
    for q in b1.SER:
        prep = b1.series(q); ks, f, r, d, p1 = b1.harm(prep, "carr", SCALE); bl = b1.blocks(ks, f, r, d, LINES[q])
        if np.isfinite(bl[m - 1]).any(): best = min(best, float(np.nanmin(bl[m - 1])))
        sel = (ks % m == 0) & ~b1.masked(f, LINES[q]); best1 = min(best1, float(p1[sel].min()))
    return (frame, m, eps, ps), best, best1
def b2_case(args):
    frame, P, eps, ps = args
    b2 = importlib.util.module_from_spec(spec2); sys.argv = ["d17b2.py", "/dev/null"]; spec2.loader.exec_module(b2)
    ph = T1 / P + np.random.default_rng(2700 + ps).uniform(); b2.b1.Z = inject(ph, frame, eps)
    best, best1 = 1.0, 1.0; f_inj = 1.0 / P
    for q in b1.SER:
        _, f0, res = b2.run_series(q); j = int(np.argmin(np.abs(f0 - f_inj))); win = slice(max(j - 1, 0), j + 2)
        best = min(best, min(float(res[K][win].min()) for K in res))
    return (frame, P, eps, ps), best, best1
if __name__ == "__main__":
    t0 = time.time()
    if MODE == "b1":
        b1.TOL = 2.0 / 9960.0; CARR = b1.clock_base("carr", T1, raw=True) * SCALE
        PREPS0 = {q: b1.series(q) for q in b1.SER}; b1.PREPS = PREPS0
        with Pool(NPROC) as pool: WR = dict(pool.map(b1.job_wrong, [(q, c) for q in b1.SER for c in b1.CLK]))
        LINES = {q: np.sort(np.concatenate([w[5] for c in b1.CLK for w in WR[(q, c)]])) for q in b1.SER}
        nsingle = 0
        for q in b1.SER:
            for c in b1.CLK:
                ks = b1.kset(b1.CT.RATE[c]); nsingle += int((~b1.masked(ks * b1.CT.RATE[c], LINES[q])).sum())
        cases = [(fr, m, e, ps) for fr in FR for m in (1, 4) for e in EPS for ps in range(1, 6)]
        if os.environ.get("D17_INJTEST"): cases = cases[:1] + cases[-1:]
        with Pool(NPROC) as pool: R = pool.map(b1_case, cases)
    else:
        b1.TOL = 2.0 / 9960.0; nsingle = 0; cases = []
        for fr, n in FR.items():
            lo = max(20 / 1440, n * 4 / 1440); per = np.exp(np.random.default_rng(17000 + n).uniform(np.log(lo), np.log(3.5), 5))
            cases += [(fr, float(P), e, ps) for P in per for e in EPS for ps in range(1, 6)]
        if os.environ.get("D17_INJTEST"): cases = cases[:1]
        with Pool(NPROC) as pool: R = pool.map(b2_case, cases)
    for c_, bp, bp1 in R[:4]: print("  case", c_, "harmonic-sum p %.2e" % bp, "single p %.2e" % bp1, flush=True)
    np.save(OUT, np.array(R, dtype=object), allow_pickle=True)
    print(f"{MODE}: {len(R)} injection cases; single-harmonic tests counted {nsingle}; {time.time()-t0:.0f} s", flush=True)
