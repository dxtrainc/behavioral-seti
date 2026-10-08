#!/usr/bin/env python3
"""[ERRATUM RERUN copy, ERRATUM_CLOCKS_PREREG.txt: true-orbit synodic + sidereal clocks, injections on carr/eq/eqS] Clock search (paper Sec. 2.10 / 5.6d): fold AIA series on MEASURED natural phases.

Clocks. Rotation clocks derive from CRLN_OBS, the measured Carrington longitude of disc centre:
  carr     Carrington rotation (the measured phase itself)
  eq       solar equatorial rate (Snodgrass-Ulrich, 14.713 deg/d sidereal)
  core     radiative-interior rate (~430 nHz sidereal)
  earthday Earth's sidereal day (0.99727 d). CONFOUNDED in SDO data: SDO's geosynchronous
           orbit has this period, so it is reported apart and never counted as a detection.
Method. Each series is binned by clock phase (M bins per cycle) over an integer number of
cycles and FFT'd, so harmonic k sits exactly on bin k*Phi. Decoy clocks are the
off-harmonic bins k*Phi +/- j (|j| = 5..60, avoiding other harmonics): the same data at
slightly wrong rates. Power over the mean of n decoys is F(2, 2n) under the null, so p = (1 + r/n)^-n
(the exponential form exp(-r) ignores the error in the estimated mean and understates the tail;
the first calibration caught this, 2026-09-23).
Series. The disc-integrated brightness is tested at all harmonics. The 10-deg Carrington
cells are tested only at k >= 32 on the rotation clocks, because a Carrington-fixed cell's
viewing angle is itself a function of rotation phase and leaks into low harmonics.
Significance. Bonferroni over every (series, clock, k) tested, at a family-wise alpha of 0.01.
Calibration: the whole search rerun with the rotation clocks at wrong rates (x(1 +- 1.5-2.5%),
clear of the eq +4.0% and core -6.1% ratios) measures the family-wise false-positive rate end to end.
Natural band (declared 2026-09-23, after the 4-month TEST run and before any full-year run): rotation-clock
harmonics with periods > 3.5 d are the Sun's own rotational modulation (active regions), and the
test run found them there. They are reported, as a positive control, but never counted.
Sensitivity. A phase-locked sinusoid is injected into the disc series at carr harmonic 128."""
import sys, math
import numpy as np
Z = dict(np.load(sys.argv[1])); ALPHA = 0.01          # in memory: forked workers must not share the zip handle
NATURAL_MAX_D = 3.5
t = Z["t"]; crln = Z["crln"]
phi_c = np.unwrap(-np.radians(crln)) / (2 * math.pi); phi_c -= phi_c[0]
CARR_SYN = 360 / 27.2753
CLOCKS = {"carr": phi_c,
          "eq": phi_c * (14.713 - 0.9856) / CARR_SYN,
          "core": phi_c * (430e-9 * 86400 * 360 - 0.9856) / CARR_SYN,
          "earthday": t / 0.99727}
import sys as _s, os as _o; _s.path.insert(0, _o.path.expanduser("~/radio")); import clocks_true as CT
_TD = t if float(np.nanmax(t) - np.nanmin(t)) > 30 else t   # t in days
CLOCKS.update({c + "S": _TD * W / 360.0 for c, W in CT.SID.items()})   # ERRATUM: sidereal twins
KMAX = {"carr": 512, "eq": 512, "core": 512, "earthday": 40, "carrS": 512, "eqS": 512, "coreS": 512}
PER = {"carr": 27.2753, "eq": 360 / (14.713 - 0.9856), "core": 360 / (430e-9 * 86400 * 360 - 0.9856), "earthday": 0.99727,
       "carrS": 360 / CT.W_CARR, "eqS": 360 / CT.W_EQ, "coreS": 360 / CT.W_CORE}

def natural(q):
    """q = (clock, k, ratio, p): True for rotation-clock harmonics in the natural band."""
    return q[0] != "earthday" and PER[q[0]] / q[1] > NATURAL_MAX_D

def runmean(tt, x, W):
    c = np.concatenate([[0], np.cumsum(x)])
    lo = np.searchsorted(tt, tt - W / 2); hi = np.searchsorted(tt, tt + W / 2, side="right")
    return (c[hi] - c[lo]) / np.maximum(hi - lo, 1)

def spectrum(tt, x, phi, M):
    """FFT of x binned in phase; returns power per bin (normalized by sample count) and Phi."""
    Phi = int(math.floor(phi.max() - phi.min()))
    ph = phi - phi.min(); g = ph < Phi
    idx = np.floor(ph[g] * M).astype(int)
    S = np.bincount(idx, weights=x[g], minlength=Phi * M)
    n = g.sum()
    return np.abs(np.fft.rfft(S))**2 / n, Phi

def test(tt, x, clock, ks):
    phi = CLOCKS[clock][sel]
    out = []
    for slow in (True, False):
        W = 10.0 if slow else 1.0
        y = x - runmean(tt, x, W)
        P, Phi = spectrum(tt, y, phi, 2048 if clock != "earthday" else 128)
        for k in ks:
            per_k = PER[clock] / k
            if slow != (per_k > 1.0): continue                 # 10-d detrend for periods > 1 d, else 1-d
            m = k * Phi
            if m + 61 >= len(P): continue                     # decoys would run past Nyquist
            js = [j for j in list(range(-60, -4)) + list(range(5, 61)) if (m + j) % Phi != 0 and 0 < m + j < len(P)]
            null = P[[m + j for j in js]].mean()
            n = len(js); r = P[m] / null
            out.append((clock, k, r, (1 + r / n) ** (-n)))    # exact: power / mean of n decoys ~ F(2, 2n)
    return out

def run(scale=1.0):
    """The whole search with every rotation clock's rate multiplied by `scale` (1 = true)."""
    global sel
    saved = {c: CLOCKS[c] for c in ("carr", "eq", "core", "carrS", "eqS", "coreS")}
    for c in saved: CLOCKS[c] = saved[c] * scale
    try:
        return _run()
    finally:
        CLOCKS.update(saved)

def _run():
    global sel
    results = []; nt = 0
    # ---- disc-integrated
    sel = np.isfinite(Z["disc"]) & (Z["disc"] > 0)
    tt = t[sel]; xd = np.log(Z["disc"][sel])
    for clock in CLOCKS:
        r = test(tt, xd, clock, range(1, KMAX[clock] + 1))
        results += [("disc",) + q for q in r]
        if clock != "earthday": nt += sum(1 for q in r if not natural(q))
    # ---- cells
    cell, mu = Z["cell"], Z["mu"]
    ncell = 0
    for i in range(cell.shape[1]):
        for j in range(cell.shape[2]):
            v = cell[:, i, j]; m_ = mu[:, i, j]; g = np.isfinite(v) & np.isfinite(m_)
            if g.sum() < 0.25 * len(v): continue
            ncell += 1
            sel = g; tt = t[g]; A = np.stack([np.ones(g.sum()), m_[g], m_[g]**2], 1)
            xc = v[g] - A @ np.linalg.lstsq(A, v[g], rcond=None)[0]
            for clock in CLOCKS:
                ks = range(1, KMAX[clock] + 1) if clock == "earthday" else range(32, KMAX[clock] + 1)
                r = test(tt, xc, clock, ks)
                results += [(f"cell{i:02d}_{j:02d}",) + q for q in r]
                if clock != "earthday": nt += sum(1 for q in r if not natural(q))
    return results, nt, ncell

import sys as _s
if len(_s.argv) > 2 and _s.argv[2] == "calibrate":
    from multiprocessing import Pool
    NCAL = int(_s.argv[3]) if len(_s.argv) > 3 else 20
    rng = np.random.default_rng(11)
    deltas = rng.choice([-1, 1], NCAL) * rng.uniform(0.015, 0.025, NCAL)   # clear of eq (+4.0%) and core (-6.1%)
    def cal(d):
        res, nt_, _ = run(1 + d)
        ps = [q[4] for q in res if q[1] != "earthday" and not natural(q[1:])]
        return d, min(ps), nt_, float(np.mean(np.array(ps) < 1e-4))
    with Pool(min(NCAL, 20)) as p:
        out = p.map(cal, deltas)
    print("calibration: the whole search on wrong-rate clocks (no signal can be phase-coherent there)")
    fires = 0
    for d, mp, nt_, f4 in out:
        thr_ = ALPHA / nt_; fires += mp < thr_
        print(f"  rate x {1+d:.4f}: min p {mp:.2e}  (Bonferroni {thr_:.2e})  fraction p<1e-4: {f4*100:.4f}% (expect 0.0100%)  {'FIRES' if mp < thr_ else ''}")
    print(f"family-wise false-positive rate: {fires}/{len(out)} (target <= {ALPHA:.0%})")
    _s.exit(0)
if len(_s.argv) > 2 and _s.argv[2] == "specific":
    # Clock specificity (2026-09-23): power at a fixed period, independent of the clock, is not a clock-locked signal.
    # 40 wrong-rate clocks map, per series, the absolute frequencies (cycles/day) where p < 1e-4; true-clock tests
    # within 2 resolution elements of such a line, or of an SDO orbital harmonic (n / sidereal day), are not counted.
    # Calibration is leave-one-out over the wrong clocks.
    from multiprocessing import Pool
    NW, LINE_P = 40, 1e-4
    rng = np.random.default_rng(11); SC = 1 + rng.choice([-1, 1], NW) * rng.uniform(0.015, 0.025, NW)
    TOL = 2.0 / (t[-1] - t[0]); SIDDAY = 0.99727
    def fabs(q, scale): return q[2] * scale / PER[q[1]]                  # cycles per day
    def counted(q): return q[1] != "earthday" and not natural(q[1:])
    def wr(scale): return [(q, fabs(q, scale)) for q in run(scale)[0] if counted(q)]
    def lines(runs):
        L = {}
        for rr in runs:
            for q, f in rr:
                if q[4] < LINE_P: L.setdefault(q[0], []).append(f)
        return {k: np.array(v) for k, v in L.items()}
    def orbital(f): n = round(f * SIDDAY); return n >= 1 and abs(f - n / SIDDAY) < TOL
    def keep(rr, L): return [(q, f) for q, f in rr if not orbital(f) and not (q[0] in L and np.any(np.abs(L[q[0]] - f) < TOL))]
    with Pool(20) as p: wrong = p.map(wr, list(SC))
    true = wr(1.0); Lall = lines(wrong)
    print(f"clock-specific mode: {NW} wrong clocks; clock-independent lines: {sum(len(v) for v in Lall.values())} in {len(Lall)} series; tolerance {TOL:.4f} c/d")
    for ser in sorted(Lall, key=lambda x: -len(Lall[x]))[:6]:
        print(f"   {ser:10s} {len(Lall[ser]):3d} hits at periods (h): {sorted(set(np.round(24 / Lall[ser], 2)))[:8]}")
    fires = 0
    for j in range(NW):
        kj = keep(wrong[j], lines(wrong[:j] + wrong[j + 1:]))
        fires += min(q[4] for q, f in kj) < ALPHA / len(kj)
    print(f"leave-one-out calibration: family-wise false-positive rate {fires}/{NW} (target <= {ALPHA:.0%})")
    kt = keep(true, Lall); thr = ALPHA / len(kt); R = np.array([q[4] for q, f in kt])
    print(f"true clocks: {len(kt)} of {len(true)} counted tests kept after masking; Bonferroni p < {thr:.2e}")
    print(f"null check: p<0.01 {np.mean(R<0.01)*100:.2f}% (1%), p<1e-3 {np.mean(R<1e-3)*100:.3f}% (0.1%)")
    for q, f in sorted(kt, key=lambda x: x[0][4])[:8]:
        print(f"  {q[0]:10s} {q[1]:5s} k={q[2]:4d}  period {24/f:7.2f} h  ratio {q[3]:6.1f}  p {q[4]:.2e}  {'DETECTION' if q[4] < thr else ''}")
    # ---- MASKED_CANDIDATE_PREREG.txt (Test 26): true-clock tests removed by the wrong-clock line mask
    thr_use = thr
    if fires > 1:
        wm = sorted(min(q[4] for q, f in keep(wrong[j], lines(wrong[:j] + wrong[j + 1:]))) for j in range(NW)); thr_use = min(thr, wm[1])
    LP = {}
    for rr in wrong:
        for q, f in rr:
            if q[4] < LINE_P: LP.setdefault(q[0], []).append((f, q[4]))
    nmask = 0; flagged = []
    for q, f in true:
        if q[4] >= thr_use or orbital(f) or q[0] not in LP: continue
        LF = np.array([a for a, b in LP[q[0]]]); near = np.abs(LF - f) < TOL
        if not near.any(): continue
        nmask += 1; lmin = min(b for (a, b), n_ in zip(LP[q[0]], near) if n_)
        if q[4] <= 1e-3 * lmin: flagged.append((q, f, lmin))
    print(f"MASKED (Test 26): {nmask} true tests below the threshold ({thr_use:.1e}) removed by the line mask; masked candidates: {len(flagged)}", flush=True)
    for q, f, lmin in sorted(flagged, key=lambda x: x[0][4])[:10]:
        print(f"  MASKED CANDIDATE {q[0]:10s} {q[1]:5s} k={q[2]:4d} period {24/f:7.2f} h  p {q[4]:.1e}  (masking line p {lmin:.1e})", flush=True)
    _s.exit(0)
results, nt, ncell = run(1.0)
thr = ALPHA / nt
print(f"frames {len(t)}  span {t[-1]-t[0]:.1f} d  cells tested {ncell}  tests counted {nt}  Bonferroni p < {thr:.2e}")
# null check: under an exponential null, 1% of decoys should exceed ln(100) x mean; checked on the true bins
R = np.array([q[4] for q in results if q[1] != "earthday" and not natural(q[1:])])
print(f"null check: fraction of counted tests with p < 0.01: {np.mean(R < 0.01)*100:.2f}% (expect ~1%),  p < 1e-3: {np.mean(R < 1e-3)*100:.3f}% (expect 0.1%)")
cnt = [q for q in results if q[1] != "earthday" and not natural(q[1:])]
nat = sorted([q for q in results if q[1] != "earthday" and natural(q[1:])], key=lambda q: q[4])
cnt.sort(key=lambda q: q[4])
print("\nstrongest counted tests (series, clock, harmonic, power/decoy-mean, p):")
for q in cnt[:12]:
    print(f"  {q[0]:10s} {q[1]:5s} k={q[2]:4d}  period {PER[q[1]]/q[2]*24:7.2f} h  ratio {q[3]:6.1f}  p {q[4]:.2e}  {'DETECTION' if q[4] < thr else ''}")
print("\nnatural rotation band (periods > %.1f d; positive control, not counted):" % NATURAL_MAX_D)
for q in nat[:6]:
    print(f"  {q[0]:10s} {q[1]:5s} k={q[2]:4d}  period {PER[q[1]]/q[2]:6.2f} d  ratio {q[3]:6.1f}  p {q[4]:.2e}")
ed = sorted([q for q in results if q[1] == "earthday"], key=lambda q: q[4])[:5]
print("\nearthday (confounded with SDO's orbit, not counted):")
for q in ed: print(f"  {q[0]:10s} k={q[2]:3d}  ratio {q[3]:6.1f}  p {q[4]:.2e}")
# ---- sensitivity: inject a phase-locked sinusoid into the disc series at carr harmonic 128
sel = np.isfinite(Z["disc"]) & (Z["disc"] > 0); tt = t[sel]; base = np.log(Z["disc"][sel])
rng = np.random.default_rng(3)
for cI in ("carr", "eqS"):                     # ERRATUM item (c): also the sidereal clock (synodic ones were never wrong here)
  kI = int(round(128 * PER[cI] / PER["carr"]))
  print("\ninjection, %s k=%d (period %.2f h), disc-integrated:" % (cI, kI, PER[cI] / kI * 24))
  for eps in (1e-4, 3e-4, 1e-3, 3e-3):
    hit = 0
    for _ in range(20):
        x = base + eps * np.sin(2 * math.pi * kI * CLOCKS[cI][sel] + rng.uniform(0, 2 * math.pi))
        r = [q for q in test(tt, x, cI, [kI])][0]
        hit += r[3] < thr
    print(f"  eps {eps:.0e} (fraction of disc brightness): recovered at Bonferroni in {hit}/20")
