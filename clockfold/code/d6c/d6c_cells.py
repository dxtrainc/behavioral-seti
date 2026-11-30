#!/usr/bin/env python3
"""D6c (D6c_PREREG.txt): d6b_cells.py + C6, the daily-sideband notch: tests within TOL (2/T) of any line in d6c_notch.txt
(h + n f_syn + m/365.25; env D6C_NOTCH) are not counted, applied through daynotch() to the true, wrong (LOO, minima) and max-T
clocks alike, and counted separately in the report; plus the registered in-notch-region injection (Carrington k nearest 1 + 17 f_syn).
D6b (D6b_PREREG.txt): d6_cells.py run on the CORRECTED cell series (d6b_correct.py, R), changed only in prep(): an injection
is added to the RAW row and the row is re-corrected (R refitted, so absorption counts against the depth); plus the registered
band-wide injection (-5 deg row, all 36 cells, Carrington k = 128). Usage: d6b_cells.py CORRECTED.npz NPROC OUT.npz
D6 (D6_PREREG.txt): HMI Dopplergram cells 2010-2025 = fold_dop_cells.py (Test 17) + C1 mean-removed fold, C2 solar-day
notch, C3 permutation max-T (1,000 clocks, default_rng(12)), C4 seeded dry runs (DRYRUN=1 D6_DRYSEED=n); per-year rotation
control (G4); injections 12 cells x 5 phases with all p-values saved (D6_NOINJ=1 skips them).
Base: HMI DOPPLERGRAM cell search (DOPPLER_PREREG.txt), from fold_fine.py. Changes: velocity folded LINEARLY (m/s, signed);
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
OUTP = sys.argv[3] if len(sys.argv) > 3 else SRC.rstrip("/") + "_d6cells.npz"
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
    _, _dix = np.unique(np.floor(t).astype(np.int64), return_inverse=True); DRYSEED = int(os.environ.get("D6_DRYSEED", "1")); UDAY = np.random.default_rng(DRYSEED).uniform(0, 1, _dix.max() + 1)[_dix]
    BASE = {c: b + UDAY for c, b in BASE.items()}; print(f"DRYRUN seed {DRYSEED}: every clock gets a random phase per UT day (null by construction)", flush=True)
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
NMT = int(os.environ.get("D6_NMAXT", "1000")); _r12 = np.random.default_rng(12)                        # C3 (as M1)
SC_MT = 1 + _r12.choice([-1, 1], NMT) * _r12.uniform(0.015, 0.025, NMT)
J = np.concatenate([np.arange(-60, -4), np.arange(5, 61)])
TOL = 2.0 / (t[-1] - t[0]); SIDDAY = 0.99727; LINE_P, KEEP_P = 1e-4, 1e-3

def runmean(tt, x, W):
    c = np.concatenate([[0], np.cumsum(x)])
    lo = np.searchsorted(tt, tt - W / 2); hi = np.searchsorted(tt, tt + W / 2, side="right")
    return (c[hi] - c[lo]) / np.maximum(hi - lo, 1)

import d6b_correct as _R                                            # D6b: the registered correction R
RAWP = os.environ.get("D6B_RAW", os.path.expanduser("~/d6/combhmiV_all.npz")); _RAW = {}
def inj_row(i, cols):
    """raw row i + injections {j: array} -> R refitted on the row -> corrected (T, NLON)"""
    if not _RAW:
        R0 = np.load(RAWP, allow_pickle=True); _RAW.update(cell=R0["cell"], mu=R0["mu"], crln=R0["crln"], tobs=R0["tobs"])
        assert np.array_equal(_RAW["tobs"], t) and np.array_equal(_RAW["crln"], Z["crln"]), "raw and corrected files disagree"
    V = _RAW["cell"][:, i, :].astype(np.float64)
    for j_, a_ in cols.items(): V[:, j_] = V[:, j_] + a_
    return _R.correct_row(V, _RAW["mu"][:, i, :].astype(np.float64), _RAW["crln"], _RAW["tobs"], NLON)[0]
def prep(i, j, inj=None, vcol=None):
    v, m = series(i, j)
    if inj is not None: v = inj_row(i, {j: inj})[:, j]            # D6b: injection into the RAW velocity, then R, then everything
    if vcol is not None: v = vcol                                   # D6b: a column of an already re-corrected row (band injection)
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
    yk = y[keep]; yk = yk - yk.mean()                                                                  # C1
    S = np.bincount(np.floor(ph[keep] * M).astype(np.int64), weights=yk, minlength=Phi * M)
    return np.abs(np.fft.rfft(S))**2 / keep.sum(), Phi

def ptests(P, Phi):
    m = KS * Phi; idx = m[:, None] + J[None, :]
    ok = (idx % Phi != 0) & (idx > 0) & (idx < len(P))
    null = np.where(ok, P[np.clip(idx, 0, len(P) - 1)], 0).sum(1) / np.maximum(ok.sum(1), 1)
    n = ok.sum(1); r = P[np.minimum(m, len(P) - 1)] / null
    return r, (1 + r / n) ** (-n.astype(float))

def orbital(f): n = np.round(f * SIDDAY); return (n >= 1) & (np.abs(f - n / SIDDAY) < TOL)
def c2(f): f = np.asarray(f, float); return (f >= 0.5) & (np.abs(f - np.round(f)) < TOL)              # C2
C6L = np.loadtxt(os.environ.get("D6C_NOTCH", os.path.join(os.path.dirname(os.path.abspath(__file__)), "d6c_notch.txt")))
def c6(f):                                                                                               # C6 (D6c)
    f = np.atleast_1d(np.asarray(f, float)); i = np.clip(np.searchsorted(C6L, f), 1, len(C6L) - 1)
    return np.minimum(np.abs(f - C6L[i - 1]), np.abs(f - C6L[i])) < TOL
def daynotch(f): return c2(f) | c6(f)                                                                    # C2 + C6
def lines(wr, exclude=None): return np.array(sorted(f for si, ci, k, p, f in wr if p < LINE_P and si != exclude))
def near_any(L, f):
    if not len(L): return np.zeros(len(f), bool)
    i = np.searchsorted(L, f); lo = L[np.clip(i - 1, 0, len(L) - 1)]; hi = L[np.clip(i, 0, len(L) - 1)]
    return np.minimum(np.abs(f - lo), np.abs(hi - f)) < TOL
def cell_job(ij):
    i, j = ij; pr = prep(i, j)
    if pr is None: return ij, None, [], None
    g, y = pr; true = np.zeros((len(CLK), len(KS))); wrong = []
    for ci, c in enumerate(CLK):
        b = base_for(c, g, i)
        for si, s in enumerate(SC):
            P, Phi = spectrum(y, b * s); r, p = ptests(P, Phi)
            if si == 0: true[ci] = p
            else:
                sel = np.flatnonzero(p < KEEP_P)
                wrong += [(si, ci, int(KS[q]), float(p[q]), float(KS[q] * s * rate_for(c, i))) for q in sel]
    L = lines(wrong); mt = np.ones(NMT)                        # C3: max-T clocks on the true clock's counted set
    for ci, c in enumerate(CLK):
        b = base_for(c, g, i)
        for jm, s in enumerate(SC_MT):
            P, Phi = spectrum(y, b * s); r, p = ptests(P, Phi); f = KS * s * rate_for(c, i)
            cnt = ~orbital(f) & ~daynotch(f) & ~near_any(L, f)
            if cnt.any(): mt[jm] = min(mt[jm], float(p[cnt].min()))
    return ij, true, wrong, mt

if __name__ == "__main__":
    t0 = time.time()
    cells = [(i, j) for i in range(NLAT) for j in range(NLON)]
    with Pool(NPROC) as pool: out = pool.map(cell_job, cells, chunksize=8)
    MTc = np.array([mt for ij, tr, w, mt in out if tr is not None]); valid = [(ij, tr, w) for ij, tr, w, mt in out if tr is not None]
    print(f"{N} frames, {t[-1]-t[0]:.0f} d; cells valid {len(valid)} of {len(cells)}; {len(CLK)} clocks x {len(KS)} harmonics x {len(SC)} rates; {time.time()-t0:.0f} s", flush=True)
    kept_p, kept_meta, nall, nday, nc6 = [], [], 0, 0, 0
    for ij, tr, w in valid:
        L = lines(w)
        for ci, c in enumerate(CLK):
            fkc = KS * rate_for(c, ij[0]); near = np.zeros(len(KS), bool)
            if len(L): near = np.min(np.abs(fkc[:, None] - L[None, :]), 1) < TOL
            keep = ~orbital(fkc) & ~daynotch(fkc) & ~near; nall += len(KS); nday += int((c2(fkc) & ~orbital(fkc)).sum()); nc6 += int((c6(fkc) & ~c2(fkc) & ~orbital(fkc)).sum())
            kept_p.append(tr[ci][keep]); kept_meta += [(ij, c, int(k)) for k in KS[keep]]
    P = np.concatenate(kept_p); thr = ALPHA / len(P)
    print(f"tests: {nall} total, {len(P)} counted after masking ({100*(1-len(P)/nall):.1f}% masked; {nday} by the C2 solar-day notch, {nc6} by the C6 daily-sideband notch); Bonferroni p < {thr:.2e}")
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
                if orbital(np.array([f]))[0] or daynotch([f])[0]: continue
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
                if si != sj or orbital(np.array([f]))[0] or daynotch([f])[0] or (len(L) and np.min(np.abs(L - f)) < TOL): continue
                mp = min(mp, p)
        wmin.append(mp)
    wmin = np.sort(np.array(wmin)); thr_emp = min(thr, wmin[1])
    print(f"wrong-clock minima (sorted, first 5): {', '.join(f'{x:.1e}' for x in wmin[:5])}; EMPIRICAL threshold {thr_emp:.2e} (Bonferroni {thr:.2e})")
    thr_reg = thr_emp if fires > 1 else thr                                    # the registered rule (MULTIPLICITY item 1)
    mT = np.sort(MTc.min(0)); THR_MT = float(mT[max(int(round(0.01 * NMT)) - 1, 0)])
    THR_DEC = min(THR_MT, thr_emp) if fires > 1 else THR_MT                     # C3
    truemin = float(P.min()); rank = int(np.sum(mT < truemin))
    nH = 0
    for j_, p_ in enumerate(np.sort(P)):                                        # Holm, each step capped by the decision threshold
        if p_ <= min(ALPHA / (len(P) - j_), THR_DEC): nH += 1
        else: break
    print(f"D6 THRESHOLDS: registered rule {thr_reg:.3e} ({'empirical' if fires > 1 else 'Bonferroni'}; {fires}/40 fire); max-T {THR_MT:.3e} "
          f"({NMT} clocks: lowest {mT[0]:.1e}, median {np.median(mT):.1e}); DECISION {THR_DEC:.3e}; true-clock min counted p {truemin:.3e} "
          f"(rank {rank} of {NMT} max-T minima); passing: decision {int(np.sum(P < THR_DEC))}, Bonferroni {int(np.sum(P < thr))}, Holm {nH}; "
          f"max-T clocks below the registered threshold {int(np.sum(mT < thr_reg))}/{NMT}", flush=True)
    band = {}
    for q in np.flatnonzero(P < 1e-6):
        (i, j), c, k = kept_meta[q]; band.setdefault((i, c, k), set()).add(j)
    print("tests below the empirical threshold (band = cells in the same latitude row with the same clock and k at p < 1e-6):")
    for q in np.argsort(P):
        if P[q] >= thr_emp: break
        (i, j), c, k = kept_meta[q]; nb = len(band.get((i, c, k), ()))
        print(f"  lat {lat_of(i):+6.2f} lon {(360.0/NLON)*(j+0.5):6.2f} {c:5s} k={k:3d} p {P[q]:.2e}  band {nb} cells{'  BAND-WIDE' if nb >= 2 else ''}")
    np.savez_compressed(OUTP, P=P, meta=np.array([f"{i},{j},{c},{k}" for (i, j), c, k in kept_meta]),
                        wmin=wmin, thr=thr, thr_emp=thr_emp, SC=SC, fires=fires, thr_reg=thr_reg, mT=mT, MTc=MTc, THR_MT=THR_MT,
                        THR_DEC=THR_DEC, truemin=truemin, rank=rank, SC_MT=SC_MT, dry=DRY, dryseed=DRYSEED if DRY else -1)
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
    if os.environ.get("D6_NOPOSCTL") != "1":
        yr = np.floor(2010 + t / 365.25).astype(int); eqrows = [i for i in range(NLAT) if abs(lat_of(i)) < 10]
        def eqrot(sel):
            co = []
            for i in eqrows:
                for j in range(NLON):
                    v_, m_ = series(i, j); gg = np.isfinite(v_) & np.isfinite(m_) & sel
                    if gg.sum() < 0.1 * sel.sum(): continue
                    cmd = np.radians(((360.0 / NLON) * (j + 0.5) - Z["crln"][gg] + 180.0) % 360.0 - 180.0)
                    A = np.stack([np.ones(gg.sum()), np.sin(cmd)], 1); co.append(np.linalg.lstsq(A, v_[gg], rcond=None)[0][1] / math.cos(math.radians(lat_of(i))))
            return np.median(co) / 1e3 if co else float("nan")
        pooled = eqrot(np.ones(N, bool)); bad = []
        print(f"G4 positive control (equatorial rows |lat| < 10): pooled {pooled:+.4f} km/s; per year (must be within 1%):")
        for y_ in np.unique(yr):
            v1 = eqrot(yr == y_); dev = 100 * (v1 / pooled - 1); bad += [int(y_)] if abs(dev) > 1 else []
            print(f"  {y_}: {v1:+.4f} km/s ({dev:+.2f}%){'  OUTSIDE 1%' if abs(dev) > 1 else ''}", flush=True)
        print(f"G4: {'PASSED' if not bad else 'FAILED for ' + str(bad)}", flush=True)
    if DRY or os.environ.get("D6_NOINJ") == "1": print(f"total {time.time()-t0:.0f} s"); sys.exit(0)
    rng2 = np.random.default_rng(7); picks = [valid[q][0] for q in rng2.choice(len(valid), 12, replace=False)]; INJ = []
    def knear(c, P_h): r_ = rate_for(c, NLAT // 2); return int(KS[np.argmin(np.abs(24.0 / (KS * r_) - P_h))])
    def kmove(c, k):                                                                    # D6c: a registered harmonic in C6 moves
        r_ = rate_for(c, NLAT // 2)                                                     # to the nearest counted one (D6c_PREREG)
        if not (bool(np.any(c6(k * r_))) or bool(np.any(c2(k * r_)))): return k
        q = min((q for q in KS if not (bool(np.any(c6(q * r_))) or bool(np.any(c2(q * r_))))), key=lambda q: (abs(q - k), q)); print(f"  NOTE {c} k={k} is notched by C6/C2: moved to k={q}"); return int(q)
    for c, kinj in [(c, kmove(c, k)) for c, k in [("carr", 128), ("carr", 250)] + [(c, knear(c, 5.1)) for c in CLK if c != "carr"]]:   # every clock family
        mi = int(np.flatnonzero(KS == kinj)[0])
        print(f"injection (square wave into the RAW velocity, before regression and detrend), {c} k={kinj} (period ~{24/(kinj*rate_for(c, NLAT // 2)):.2f} h), 12 random cells:")
        for eps in [float(e) for e in os.environ.get("FOLD_EPS", "0.3,1,3,10,30").split(",")]:
            ps_ = []
            for (i, j) in picks:
                for ph_ in range(5):
                    ba = base_all(c, i); sq = eps * np.sign(np.sin(2 * math.pi * kinj * ba + rng2.uniform(0, 2 * math.pi)))
                    g, y = prep(i, j, inj=sq); b = ba[g]
                    Pw, Phi = spectrum(y, b); r, p = ptests(Pw, Phi); ps_.append(float(p[mi]))
            INJ.append((c, kinj, eps, ps_)); ps_ = np.array(ps_)
            print(f"  {eps:g} m/s: recovered at DECISION {int(np.sum(ps_ < THR_DEC))}/60, at registered {int(np.sum(ps_ < thr_reg))}/60", flush=True)
    np.save(OUTP.replace(".npz", "_inj.npy"), np.array(INJ, dtype=object), allow_pickle=True)
    # D6b registered BAND-WIDE injection: the same Carrington k = 128 square wave in all 36 cells of the -5 deg row (the case R
    # can absorb most), eps 1, 3, 10 m/s, 5 phases; one R refit per realisation; reported separately.
    ib = int(np.argmin([abs(lat_of(i) + 5.0) for i in range(NLAT)])); mi = int(np.flatnonzero(KS == 128)[0]); rng3 = np.random.default_rng(8); BAND = []
    print(f"band-wide injection: row lat {lat_of(ib):+.1f}, all {NLON} cells, carr k=128:")
    for eps in (1.0, 3.0, 10.0):
        for ph_ in range(5):
            sq = eps * np.sign(np.sin(2 * math.pi * 128 * base_all("carr", ib) + rng3.uniform(0, 2 * math.pi)))
            Vc = inj_row(ib, {j: sq for j in range(NLON)}); ps_ = []
            for j in range(NLON):
                pr = prep(ib, j, vcol=Vc[:, j])
                if pr is None: continue
                g, y = pr; Pw, Phi = spectrum(y, base_all("carr", ib)[g]); r, p = ptests(Pw, Phi); ps_.append(float(p[mi]))
            ps_ = np.array(ps_); BAND.append((eps, ph_, ps_))
            print(f"  {eps:g} m/s phase {ph_}: cells below DECISION {int(np.sum(ps_ < THR_DEC))}/{len(ps_)}, below registered {int(np.sum(ps_ < thr_reg))}, min p {ps_.min():.1e}", flush=True)
    np.save(OUTP.replace(".npz", "_band.npy"), np.array(BAND, dtype=object), allow_pickle=True)
    # D6c registered in-notch-region injection: 12 cells x 5 phases at the Carrington harmonic nearest 1 + 17 f_syn; reports whether
    # that harmonic is notched (not counted) and the p-values anyway
    kN = int(KS[np.argmin(np.abs(KS * rate_for("carr", 0) - (1 + 17 * rate_for("carr", 0))))]); fN = kN * rate_for("carr", 0); miN = int(np.flatnonzero(KS == kN)[0])
    print(f"in-notch-region injection: carr k={kN} (f {fN:.5f} c/d; 1 + 17 f_syn = {1 + 17 * rate_for('carr', 0):.5f}); notched by C6: {bool(np.any(c6(fN)))}, by C2: {bool(np.any(c2(fN)))}"); NOT_ = []
    for eps in [float(e) for e in os.environ.get("FOLD_EPS", "0.3,1,3,10").split(",")]:
        ps_ = []
        for (i, j) in picks:
            for ph_ in range(5):
                ba = base_all("carr", i); sq = eps * np.sign(np.sin(2 * math.pi * kN * ba + rng2.uniform(0, 2 * math.pi)))
                g, y = prep(i, j, inj=sq); Pw, Phi = spectrum(y, ba[g]); r, p = ptests(Pw, Phi); ps_.append(float(p[miN]))
        ps_ = np.array(ps_); NOT_.append((eps, ps_))
        print(f"  {eps:g} m/s: p below DECISION {int(np.sum(ps_ < THR_DEC))}/60 ({'NOT COUNTED - notched' if bool(np.any(c6(fN))) else 'counted'})", flush=True)
    np.save(OUTP.replace(".npz", "_notchinj.npy"), np.array(NOT_, dtype=object), allow_pickle=True)
    print(f"total {time.time()-t0:.0f} s")
