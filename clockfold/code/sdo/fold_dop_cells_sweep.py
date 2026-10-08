#!/usr/bin/env python3
"""[SENSITIVITY SWEEP copy (fold_dop_cells), SENS_CURVES_PREREG.txt + SENS_CURVES_IMPL2.txt] HMI DOPPLERGRAM cell search (DOPPLER_PREREG.txt), from fold_fine.py. Changes: velocity folded LINEARLY (m/s, signed);
injection is a square wave added to the RAW cell velocity BEFORE the geometry regression and detrend; DRYRUN=1 gives each
UT day its own random clock phase (a genuine null); positive control = the rotation velocity in the geometry fit.
Base: Fine-grid rotation-clock search (paper Sec. 5.6d), vectorized for thousands of cells.

Data: a combined multi-year record from reduce_frames_fine.py + combine_years.py (2.5-deg Carrington cells, 48 x 144).
Clocks: Carrington (measured, time-anchored phase), equatorial, radiative-interior, and each cell's LOCAL latitude rate;
harmonics k = 32..512
(bits ~0.85 d down to ~1.2 h; k >= 32 also keeps clear of the geometric leakage a Carrington-fixed cell's changing
viewing angle puts into low harmonics). Statistic and null exactly as fold_clock.py: power at harmonic k over the mean
of local off-harmonic decoy bins, p = (1 + r/n)^-n. Clock specificity exactly as the specific mode: 40 wrong-rate clocks
(x(1 +- 1.5-2.5%)) map each cell's clock-independent lines (p < 1e-4); true-clock tests within 2 resolution elements of
a line or of an SDO orbital harmonic (n / sidereal day) are not counted. Bonferroni over every counted test at 0.01.
Calibration: leave-one-out over the wrong clocks, at the true clock's threshold. Sensitivity: injection into random cells.
Speed: each cell is regressed and detrended once and reused for all 3 clocks x 41 rates; decoy means are one gather.
Usage: fold_fine.py COMBINED_FINE.npz [NPROC]"""
import sys, math, time
import numpy as np
from multiprocessing import Pool

import os
SRC = sys.argv[1]; NPROC = int(sys.argv[2]) if len(sys.argv) > 2 else 32
if os.path.isdir(SRC):                                              # low-memory: combine_mm.py directory, memory-mapped
    Z = {k: np.load(os.path.join(SRC, k + ".npy")) for k in ("t", "tobs", "phic", "crln")}
    CELLT = np.load(os.path.join(SRC, "cellT.npy"), mmap_mode="r"); MUT = np.load(os.path.join(SRC, "muT.npy"), mmap_mode="r")
    NLAT, NLON = (int(x) for x in np.load(os.path.join(SRC, "grid.npy")))
    def series(i, j): q = i * NLON + j; return np.asarray(CELLT[q]), np.asarray(MUT[q])
else:
    Z = dict(np.load(SRC))
    CELL, MU = Z["cell"], Z["mu"]; NLAT, NLON = CELL.shape[1], CELL.shape[2]
    def series(i, j): return CELL[:, i, j], MU[:, i, j]
t = Z["tobs"] if "tobs" in Z else Z["t"]; N = len(t)
ALPHA, M = 0.01, 2048
KS = np.arange(32, int(__import__('os').environ.get('FOLD_KMAX', '512')) + 1)   # hourly data (HMI): 300, below Nyquist
# Central disc only (amended 2026-09-25, BEFORE the fine-grid run): the first 16-yr 10-deg run flagged Carrington k=45 in the
# equatorial band. A Carrington-fixed cell's viewing angle repeats exactly with Carrington rotation, and near the limb the
# brightness correction leaves a residual that repeats with it: mu itself carried k=45 at p = 1e-19, and the flag vanished
# for mu > 0.6. Wrong clocks cannot catch such an artifact, because it is locked to the TRUE clock like a real signal.
import os as _os
MUMIN = float(_os.environ.get("FOLD_MUMIN", "0.6"))
MINFRAC = float(_os.environ.get("FOLD_MINFRAC", "0.10"))   # a cell spends ~1/4 of each rotation at mu > 0.6
# DOPPLER_PREREG Amendment 1: synodic clocks follow Earth's TRUE orbit via the ephemeris Carrington phase,
# phase = phic + (W - W_CARR) t / 360 (W sidereal deg/d), not the mean motion (annual +-2.06 deg error); SIDEREAL twins added.
W_CARR, W_EQ, W_CORE = 14.1844, 14.713, 430e-9 * 86400 * 360
PHIC = Z["phic"] - Z["phic"][0]
RATE = {"carr": 1 / 27.2753, "eq": (W_EQ - 0.9856) / 360.0, "core": (W_CORE - 0.9856) / 360.0,
        "carrS": W_CARR / 360.0, "eqS": W_EQ / 360.0, "coreS": W_CORE / 360.0}                       # mean cycles/day
BASE = {"carr": PHIC, "eq": PHIC + (W_EQ - W_CARR) * t / 360.0, "core": PHIC + (W_CORE - W_CARR) * t / 360.0,
        "carrS": t * RATE["carrS"], "eqS": t * RATE["eqS"], "coreS": t * RATE["coreS"]}
DRY = os.environ.get("DRYRUN") == "1"
if DRY:
    _, _dix = np.unique(np.floor(t).astype(np.int64), return_inverse=True); UDAY = np.random.default_rng(99).uniform(0, 1, _dix.max() + 1)[_dix]
    BASE = {c: b + UDAY for c, b in BASE.items()}; print("DRYRUN: every clock gets a random phase per UT day (null by construction)", flush=True)
else:
    UDAY = np.zeros(N)
CLK = ["carr", "eq", "core", "local", "carrS", "eqS", "coreS", "localS"]
# "local" (added 2026-09-25): a probe embedded at some latitude and moving with the surface there would lock to the
# Sun's rotation AT THAT LATITUDE (Snodgrass & Ulrich 1990, magnetic, synodic from SDO), so each cell is also folded at
# its own latitude's rate. At 40 deg that is ~9% slower than the equator, which an equator-rate fold would smear out.
def lat_of(i): return -60.0 + (120.0 / NLAT) * (i + 0.5)
def rate_local(i):
    s2 = math.sin(math.radians(lat_of(i)))**2
    return (14.713 - 2.396 * s2 - 1.787 * s2 * s2 - 0.9856) / 360.0
def w_local(i):
    s2 = math.sin(math.radians(lat_of(i)))**2; return 14.713 - 2.396 * s2 - 1.787 * s2 * s2      # sidereal deg/d
def rate_for(c, i): return rate_local(i) if c == "local" else w_local(i) / 360.0 if c == "localS" else RATE[c]
def base_all(c, i):
    if c == "local": return PHIC + (w_local(i) - W_CARR) * t / 360.0 + UDAY
    if c == "localS": return t * w_local(i) / 360.0 + UDAY
    return BASE[c]
def base_for(c, g, i): return base_all(c, i)[g]
NW = 40; rng = np.random.default_rng(11)
SC = np.concatenate([[1.0], 1 + rng.choice([-1, 1], NW) * rng.uniform(0.015, 0.025, NW)])
J = np.concatenate([np.arange(-60, -4), np.arange(5, 61)])
TOL = 2.0 / (t[-1] - t[0]); SIDDAY = 0.99727; LINE_P, KEEP_P = 1e-4, 1e-3

def runmean(tt, x, W):
    c = np.concatenate([[0], np.cumsum(x)])
    lo = np.searchsorted(tt, tt - W / 2); hi = np.searchsorted(tt, tt + W / 2, side="right")
    return (c[hi] - c[lo]) / np.maximum(hi - lo, 1)

def prep(i, j, inj=None):
    v, m = series(i, j)
    if inj is not None: v = v + inj                                 # injection into the RAW velocity, before everything
    g = np.isfinite(v) & np.isfinite(m); g[g] = m[g] > MUMIN
    if g.sum() < MINFRAC * N: return None
    # Geometry regressors (amended 2026-09-25): viewing angle mu AND east-west position. A Carrington-fixed cell at the same
    # mu on the rotating-in (east) and rotating-out (west) limb is not equivalent, and that asymmetry repeats every rotation.
    cmd = np.radians(((360.0 / NLON) * (j + 0.5) - Z["crln"][g] + 180.0) % 360.0 - 180.0)     # central-meridian distance
    x_ = np.sin(cmd); mg = m[g]
    A = np.stack([np.ones(g.sum()), mg, mg**2, mg**3, x_, x_**2, x_ * mg, x_**3], 1)
    x = v[g] - A @ np.linalg.lstsq(A, v[g], rcond=None)[0]
    tt = t[g]; return g, x - runmean(tt, x, 1.0)                 # all k >= 32 have periods < 1 d: the 1-d detrend

def spectrum(y, phi):
    ph = phi - phi.min(); Phi = int(math.floor(ph.max())); keep = ph < Phi
    S = np.bincount(np.floor(ph[keep] * M).astype(np.int64), weights=y[keep], minlength=Phi * M)
    return np.abs(np.fft.rfft(S))**2 / keep.sum(), Phi

def ptests(P, Phi):
    m = KS * Phi; idx = m[:, None] + J[None, :]
    ok = (idx % Phi != 0) & (idx > 0) & (idx < len(P))
    null = np.where(ok, P[np.clip(idx, 0, len(P) - 1)], 0).sum(1) / np.maximum(ok.sum(1), 1)
    n = ok.sum(1); r = P[np.minimum(m, len(P) - 1)] / null
    return r, (1 + r / n) ** (-n.astype(float))

def cell_job(ij):
    i, j = ij; pr = prep(i, j)
    if pr is None: return ij, None, []
    g, y = pr; true = np.zeros((len(CLK), len(KS))); wrong = []
    for ci, c in enumerate(CLK):
        b = base_for(c, g, i)
        for si, s in enumerate(SC):
            P, Phi = spectrum(y, b * s); r, p = ptests(P, Phi)
            if si == 0: true[ci] = p
            else:
                sel = np.flatnonzero(p < KEEP_P)
                wrong += [(si, ci, int(KS[q]), float(p[q]), float(KS[q] * s * rate_for(c, i))) for q in sel]
    return ij, true, wrong

if __name__ == "__main__":
    t0 = time.time()
    cells = [(i, j) for i in range(NLAT) for j in range(NLON)]
    with Pool(NPROC) as pool: out = pool.map(cell_job, cells, chunksize=8)
    valid = [(ij, tr, w) for ij, tr, w in out if tr is not None]
    print(f"{N} frames, {t[-1]-t[0]:.0f} d; cells valid {len(valid)} of {len(cells)}; {len(CLK)} clocks x {len(KS)} harmonics x {len(SC)} rates; {time.time()-t0:.0f} s", flush=True)
    def orbital(f): n = np.round(f * SIDDAY); return (n >= 1) & (np.abs(f - n / SIDDAY) < TOL)
    def lines(wr, exclude=None): return np.array(sorted(f for si, ci, k, p, f in wr if p < LINE_P and si != exclude))
    kept_p, kept_meta, nall = [], [], 0
    for ij, tr, w in valid:
        L = lines(w)
        for ci, c in enumerate(CLK):
            fkc = KS * rate_for(c, ij[0]); near = np.zeros(len(KS), bool)
            if len(L): near = np.min(np.abs(fkc[:, None] - L[None, :]), 1) < TOL
            keep = ~orbital(fkc) & ~near; nall += len(KS)
            kept_p.append(tr[ci][keep]); kept_meta += [(ij, c, int(k)) for k in KS[keep]]
    P = np.concatenate(kept_p); thr = ALPHA / len(P)
    print(f"tests: {nall} total, {len(P)} counted after masking ({100*(1-len(P)/nall):.1f}% masked); Bonferroni p < {thr:.2e}")
    print(f"null check: p<0.01 {np.mean(P<0.01)*100:.3f}% (1%), p<1e-3 {np.mean(P<1e-3)*100:.4f}% (0.1%)")
    o = np.argsort(P)[:10]
    print(f"strongest counted tests (central disc, mu > {MUMIN}); geometry = the cell's viewing-angle series folded at the same clock and harmonic:")
    for q in o:
        (i, j), c, k = kept_meta[q]
        dl, dn = 180.0 / (NLAT / (120.0 / 180.0)) if False else 120.0 / NLAT, 360.0 / NLON
        v_, m_ = series(i, j); gg = np.isfinite(v_) & np.isfinite(m_); gg[gg] = m_[gg] > MUMIN
        mm = m_[gg] - runmean(t[gg], m_[gg], 1.0); Pm, Phim = spectrum(mm, base_for(c, gg, i)); _, pm = ptests(Pm, Phim)
        pgeo = pm[int(np.flatnonzero(KS == k)[0])]
        print(f"  cell lat {-60+dl*(i+0.5):+6.2f} lon {dn*(j+0.5):6.2f}  {c:5s} k={k:3d}  period {24/(k*rate_for(c, i)):6.2f} h  p {P[q]:.2e}  geometry p {pgeo:.1e}  {'DETECTION' if P[q] < thr else ''}{' (geometry-locked!)' if pgeo < 1e-4 else ''}")
    fires = 0                                                       # leave-one-out calibration at the true threshold
    for sj in range(1, len(SC)):
        mp = 1.0
        for ij, tr, w in valid:
            cand = [(ci, k, p, f) for si, ci, k, p, f in w if si == sj]
            if not cand: continue
            L = lines(w, exclude=sj)
            for ci, k, p, f in cand:
                if orbital(np.array([f]))[0]: continue
                if len(L) and np.min(np.abs(L - f)) < TOL: continue
                mp = min(mp, p)
        fires += mp < thr
    print(f"leave-one-out calibration: {fires}/{NW} wrong clocks fire at the true threshold (target <= {ALPHA:.0%})")
    # EMPIRICAL CALIBRATION (2026-09-26): when the analytic null does not hold that far into the tail, set the family-wise
    # threshold from the wrong clocks themselves: at most 1 of 40 may fire, so the threshold sits below the SECOND-smallest
    # wrong-clock minimum. Everything is saved, so this and any band analysis can be redone without re-folding.
    wmin = []
    for sj in range(1, len(SC)):
        mp = 1.0
        for ij, tr, w in valid:
            L = lines(w, exclude=sj)
            for si, ci, k, p, f in w:
                if si != sj or orbital(np.array([f]))[0] or (len(L) and np.min(np.abs(L - f)) < TOL): continue
                mp = min(mp, p)
        wmin.append(mp)
    wmin = np.sort(np.array(wmin)); thr_emp = min(thr, wmin[1])
    print(f"wrong-clock minima (sorted, first 5): {', '.join(f'{x:.1e}' for x in wmin[:5])}; EMPIRICAL threshold {thr_emp:.2e} (Bonferroni {thr:.2e})")
    # ---- MASKED_CANDIDATE_PREREG.txt (Test 26): true-clock tests removed by the wrong-clock line mask
    thr_use = thr_emp; nmask = 0; flagged = []
    for ij, tr, w in valid:
        LF = np.array([f for si, ci, k, p, f in w if p < LINE_P]); LPv = np.array([p for si, ci, k, p, f in w if p < LINE_P])
        if not len(LF): continue
        for ci, c in enumerate(CLK):
            fkc = KS * rate_for(c, ij[0])
            for qq in np.flatnonzero(tr[ci] < thr_use):
                if orbital(np.array([fkc[qq]]))[0]: continue
                near = np.abs(LF - fkc[qq]) < TOL
                if not near.any(): continue
                nmask += 1; lmin = LPv[near].min()
                if tr[ci][qq] <= 1e-3 * lmin: flagged.append((ij, c, int(KS[qq]), float(tr[ci][qq]), float(fkc[qq]), float(lmin)))
    print(f"MASKED (Test 26): {nmask} true tests below the threshold ({thr_use:.1e}) were removed by the line mask; "
          f"masked candidates (>= 1e3 stronger than the masking line): {len(flagged)}", flush=True)
    for (i, j), c, k, pp, f, lmin in sorted(flagged, key=lambda x: x[3])[:10]:
        print(f"  MASKED CANDIDATE cell lat {lat_of(i):+6.2f} lon {(360.0/NLON)*(j+0.5):6.2f} {c:6s} k={k:3d} period {24/f:6.2f} h  p {pp:.1e}  (masking line p {lmin:.1e})", flush=True)
    band = {}
    for q in np.flatnonzero(P < 1e-6):
        (i, j), c, k = kept_meta[q]; band.setdefault((i, c, k), set()).add(j)
    print("tests below the empirical threshold (band = cells in the same latitude row with the same clock and k at p < 1e-6):")
    for q in np.argsort(P):
        if P[q] >= thr_emp: break
        (i, j), c, k = kept_meta[q]; nb = len(band.get((i, c, k), ()))
        print(f"  lat {lat_of(i):+6.2f} lon {(360.0/NLON)*(j+0.5):6.2f} {c:5s} k={k:3d} p {P[q]:.2e}  band {nb} cells{'  BAND-WIDE' if nb >= 2 else ''}")
    np.savez_compressed(SRC.rstrip("/") + "_aud_foldresults.npz", P=P, meta=np.array([f"{i},{j},{c},{k}" for (i, j), c, k in kept_meta]),
                        wmin=wmin, thr=thr, thr_emp=thr_emp, SC=SC)
    # POSITIVE CONTROL: the Sun's rotation, from a fit of raw cell velocity to sin(central-meridian distance), per latitude row
    print("positive control: rotation velocity = coefficient of sin(CMD) / cos(lat), median over each row's cells (km/s):")
    for i in range(NLAT):
        co = []
        for j in range(NLON):
            v_, m_ = series(i, j); gg = np.isfinite(v_) & np.isfinite(m_)
            if gg.sum() < 0.1 * N: continue
            cmd = np.radians(((360.0 / NLON) * (j + 0.5) - Z["crln"][gg] + 180.0) % 360.0 - 180.0)
            A = np.stack([np.ones(gg.sum()), np.sin(cmd)], 1); co.append(np.linalg.lstsq(A, v_[gg], rcond=None)[0][1])
        if co: print(f"  lat {lat_of(i):+6.1f}: {np.median(co) / 1e3 / math.cos(math.radians(lat_of(i))):+.3f} km/s ({len(co)} cells)")
    rng2 = np.random.default_rng(7); picks = [valid[q][0] for q in rng2.choice(len(valid), 12, replace=False)]
    def knear(c, P_h): r_ = rate_for(c, NLAT // 2); return int(KS[np.argmin(np.abs(24.0 / (KS * r_) - P_h))])
    for c, kinj in [("carr", int(kk)) for kk in os.environ["SWEEP_K"].split(",")]:
        mi = int(np.flatnonzero(KS == kinj)[0])
        print(f"injection (square wave into the RAW velocity, before regression and detrend), {c} k={kinj} (period ~{24/(kinj*rate_for(c, NLAT // 2)):.2f} h), 12 random cells:")
        for eps in [float(e) for e in os.environ.get("FOLD_EPS", "1,3,10,30").split(",")]:
            hit = 0
            for (i, j) in picks:
                ba = base_all(c, i); sq = eps * np.sign(np.sin(2 * math.pi * kinj * ba + rng2.uniform(0, 2 * math.pi)))
                g, y = prep(i, j, inj=sq); b = ba[g]
                Pw, Phi = spectrum(y, b); r, p = ptests(Pw, Phi); hit += p[mi] < thr
            print(f"  SWEEP k={kinj} ({24/(kinj*rate_for(c, NLAT // 2)):.2f} h) eps {eps:g} m/s: recovered in {hit}/12", flush=True)
    print(f"total {time.time()-t0:.0f} s")
