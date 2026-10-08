#!/usr/bin/env python3
"""Cell implementation of the Amendment-3 peak rule on the 16-yr HMI cell search (combhmiM_cells10): validation and
false-alarm calibration with KNOWN injections (not blind), using the frozen cell pipeline (fold_fine_family.py, imported)
and its registered empirical threshold (3.89e-11, fold_hmiM_16_cells_aud.txt).
MODE val: a clock signal in one random valid cell (rows 2-9): sidereal clock (carrS, eqS, coreS, localS), harmonic with a
  wrong-clock harmonic within 0.25 res (coincidence-prone) and 3k above k_max (family rule cannot act), sine or square,
  amplitude log-uniform 2-5 x 1e-2 (the 16-yr cell sensitivity at 5.1 h). Recovered = masked test past the threshold that
  the peak rule reports (or a counted test past the threshold).
MODE fp: a clock-free sinusoid within 2 res of a random true harmonic (any of the 8 clocks), amplitude log-uniform
  0.02-0.2; every true test of that cell within 2 res of it that passes the threshold and is masked goes through the peak
  rule; a PEAK CANDIDATE there is a false alarm.
Usage: cell_peaksim.py DIR val|fp NTRIAL [NPROC]"""
import sys, os, math, numpy as np
from multiprocessing import Pool
DIR, MODE, NT = sys.argv[1], sys.argv[2], int(sys.argv[3]); NPROC = int(sys.argv[4]) if len(sys.argv) > 4 else 16
sys.argv = ["fold_fine_family.py", DIR, "1"]; sys.path.insert(0, os.path.expanduser("~/blind")); sys.path.insert(0, os.path.expanduser("~/sdo"))
import fold_fine_family as F
from peakrule import verdict
THR = 3.89e-11; SPAN = F.t[-1] - F.t[0]; KMAX = int(F.KS.max()); SIDE = ("carrS", "eqS", "coreS", "localS")
ORIG = F.series; INJ = {}
def series_inj(i, j):
    v, m = ORIG(i, j); v = np.array(v, float)
    if (i, j) in INJ: v = v + INJ[(i, j)]
    return v, m
F.series = series_inj
def wrong_freqs(i):
    return np.sort(np.concatenate([F.KS[None, :] * F.rate_for(c, i) * F.SC[1:, None] for c in F.CLK], axis=None))
def masking(i, g, y, f0):
    DL = []; LP = []
    for c2 in F.CLK:
        b2 = F.base_for(c2, g, i)
        for si in range(1, len(F.SC)):
            fr = F.KS * F.SC[si] * F.rate_for(c2, i); near = np.flatnonzero(np.abs(fr - f0) < F.TOL)
            if not len(near): continue
            P2, Phi2 = F.spectrum(y, b2 * F.SC[si]); _, p2 = F.ptests(P2, Phi2)
            for q in near:
                if p2[q] < F.LINE_P: DL.append((fr[q] - f0) * SPAN); LP.append(p2[q])
    return DL, LP
def peak(i, g, y, c, k):
    b = F.base_for(c, g, i); f0 = k * F.rate_for(c, i); dg = np.arange(-1.0, 1.0001, 0.01)
    pw = np.array([abs(np.mean(y * np.exp(-2j * np.pi * k * (1 + d / (SPAN * f0)) * b)))**2 for d in dg]); m = int(np.argmax(pw))
    dm = 0.5 * (pw[m-1] - pw[m+1]) / (pw[m-1] - 2 * pw[m] + pw[m+1]) if 0 < m < len(dg) - 1 else 0.0
    return dg[m] + 0.01 * dm
def valid_cells():
    return [(i, j) for i in range(2, 10) for j in range(F.NLON) if ORIG(i, j) is not None]
def trial(n):
    rr = np.random.default_rng(5000 + n)
    while True:
        i, j = int(rr.integers(2, 10)), int(rr.integers(0, F.NLON)); INJ.clear(); pr = F.prep(i, j)
        if pr is not None: break
    g0, _ = pr; t = F.t; fw = wrong_freqs(i)
    if MODE == "val":
        cand = []
        for c in SIDE:
            for k in F.KS[F.KS * 3 > KMAX]:
                f = k * F.rate_for(c, i); q = np.searchsorted(fw, f)
                d = min(abs(f - fw[max(q - 1, 0)]), abs(fw[min(q, len(fw) - 1)] - f)) * SPAN
                n_ = round(f * F.SIDDAY)
                if d < 0.25 and not (n_ >= 1 and abs(f - n_ / F.SIDDAY) < F.TOL): cand.append((c, int(k)))
        c, k = cand[int(rr.integers(len(cand)))]; kind = "sine" if rr.random() < 0.5 else "square"
        amp = 10 ** rr.uniform(math.log10(0.02), math.log10(0.05)); ph = rr.uniform(0, 1)
        x = 2 * np.pi * (k * F.base_all(c, i) + ph); INJ[(i, j)] = amp * (np.sin(x) if kind == "sine" else np.sign(np.sin(x)))
        g, y = F.prep(i, j); b = F.base_for(c, g, i); P, Phi = F.spectrum(y, b); _, p = F.ptests(P, Phi)
        p0 = float(p[int(np.flatnonzero(F.KS == k)[0])]); f0 = k * F.rate_for(c, i)
        if p0 >= THR: return n, f"VAL cell ({i},{j}) {c} k={k} {kind} amp {amp:.3f}: p {p0:.1e} NOT past the threshold (below the limit)"
        DL, LP = masking(i, g, y, f0)
        if not DL: return n, f"VAL cell ({i},{j}) {c} k={k} {kind} amp {amp:.3f}: p {p0:.1e} COUNTED (not masked) -> recovered"
        dh = peak(i, g, y, c, k); r_, sg, ok, why = verdict(p0, 112, dh, DL)
        return n, f"VAL cell ({i},{j}) {c} k={k} {kind} amp {amp:.3f}: p {p0:.1e} masked (strongest line {min(LP):.1e}) -> {'PEAK CANDIDATE (recovered)' if ok else 'not recovered'} | {why}"
    # fp
    c0 = F.CLK[int(rr.integers(len(F.CLK)))]; k0 = int(F.KS[int(rr.integers(len(F.KS)))])
    fl = k0 * F.rate_for(c0, i) + rr.uniform(-2, 2) / SPAN; amp = 10 ** rr.uniform(math.log10(0.02), math.log10(0.2))
    INJ[(i, j)] = amp * np.sin(2 * np.pi * fl * t + rr.uniform(0, 2 * np.pi))
    g, y = F.prep(i, j); out = []
    for c in F.CLK:
        b = F.base_for(c, g, i); P, Phi = F.spectrum(y, b); _, p = F.ptests(P, Phi)
        for q in np.flatnonzero(np.abs(F.KS * F.rate_for(c, i) - fl) < F.TOL):
            if p[q] >= THR: continue
            k = int(F.KS[q]); f0 = k * F.rate_for(c, i); DL, LP = masking(i, g, y, f0)
            if not DL: out.append(f"{c} k={k} p {p[q]:.1e} COUNTED (a false alarm of the ORIGINAL rule)"); continue
            dh = peak(i, g, y, c, k); r_, sg, ok, why = verdict(float(p[q]), 112, dh, DL)
            out.append(f"{c} k={k} (line at {(fl - f0) * SPAN:+.3f} res) p {p[q]:.1e}: {'PEAK CANDIDATE (FALSE ALARM)' if ok else 'masked, rejected'} | {why}")
    return n, f"FP cell ({i},{j}) line {fl:.5f} c/d amp {amp:.3f}: " + ("; ".join(out) if out else "no true test past the threshold nearby")
if __name__ == "__main__":
    with Pool(NPROC) as pool:
        res = pool.map(trial, range(NT))
    for n, s in sorted(res): print(s, flush=True)
    if MODE == "val":
        rec = sum("recovered" in s and "not recovered" not in s for _, s in res); past = sum("NOT past" not in s for _, s in res)
        print(f"SUMMARY val: {NT} injections; {past} past the threshold; recovered {rec} "
              f"(masked + peak rule {sum('PEAK CANDIDATE' in s for _, s in res)}, counted {sum('COUNTED' in s for _, s in res)})")
    else:
        print(f"SUMMARY fp: {NT} clock-free lines near true harmonics; masked tests past the threshold "
              f"{sum(s.count('masked, rejected') + s.count('FALSE ALARM') for _, s in res)}; peak-rule FALSE ALARMS "
              f"{sum(s.count('FALSE ALARM') for _, s in res)}; counted (original-rule false alarms) {sum(s.count('COUNTED') for _, s in res)}")
