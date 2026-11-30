#!/usr/bin/env python3
"""D6 (D6_PREREG.txt): disc part = fold_dop_disc.py (Test 17) + C1 mean-removed fold, C2 solar-day notch, C3 max-T (1,000
clocks, default_rng(12)), C4 seeded dry runs (DRYRUN=1 D6_DRYSEED=n); injections 5 phases, p-values saved (D6_NOINJ=1 skips).
Usage: d6_disc.py COMBINED.npz OUT.npz
Base: HMI DOPPLERGRAM disc-mean search (DOPPLER_PREREG.txt), from fold_disc16_orb.py: velocity LINEAR (m/s); square-wave
injection before the orbital fit; DRYRUN=1 = random clock phase per UT day. Base: 16-year DISC-INTEGRATED rotation-clock search. Same statistic, masks and calibration as the
clock-specific mode: harmonics k = 8..512 of the Carrington, equatorial and interior clocks (periods < 3.5 d; slower is
the Sun's own rotational modulation and is not counted); a 10-d detrend for periods > 1 d, else 1 d; local off-harmonic
decoys, p = (1+r/n)^-n; SDO orbital harmonics and the lines 40 wrong-rate clocks find (p < 1e-4) are masked;
leave-one-out calibration; injection at Carrington k = 128. No per-cell geometry: the whole disc is always in view.
ORBITAL FIT (2026-09-26): the disc record carries SDO's geosynchronous-orbit signal (p ~ 1e-59 at 24 h in 2014), which
inflated the local decoy null (0% of tests below p = 0.01 without it). Before folding, a Fourier series in orbital phase
(period 0.99727 d, 8 harmonics, plus a linear trend) is fitted and removed separately in each Carrington rotation, so its
amplitude can drift. That notches +-1.5/27.27 c/d around each orbital harmonic, and tests there are masked. Injected
signals go in BEFORE the fit, so any absorption is charged to the sensitivity.
WINDOWS (amended 2026-09-26): the fit windows were Carrington rotations, so every window join fell at Carrington phase 0.
On the HMI disc-mean |B| (11% rms rotational swing) the joins left a residual that repeats every rotation and put power
on every Carrington harmonic: 22% of tests below p = 0.01, 5/40 wrong clocks firing, p down to 5e-10. Default is now
fixed 27-d windows, which are NOT locked to any tested clock (DISC_WIN=carr restores the old behaviour, none skips the
fit; none fails calibration on both series because the orbital line then leaks into the wrong clocks).
Usage: fold_disc16_orb.py [COMBINED.npz]   env: FOLD_KMAX, FOLD_EPS, DISC_WIN"""
import math, sys, os, numpy as np
OUTP = sys.argv[2] if len(sys.argv) > 2 else "d6_disc.npz"
Z = np.load(sys.argv[1] if len(sys.argv) > 1 else "comb1700_all.npz"); t = Z["tobs"]; phic = Z["phic"] - Z["phic"][0]
x0 = Z["disc"].astype(float); g = np.isfinite(x0); t, phic, x0 = t[g], phic[g], x0[g]
SIDDAY = 0.99727
import os as _o; _wm = _o.environ.get("DISC_WIN", "t27")       # orbital-fit windows (see WINDOWS note in the docstring)
if _wm == "carr": WIN = np.floor(phic).astype(int)
elif _wm == "none": WIN = None
else: WIN = np.floor((t - t[0]) / float(_wm[1:]) + 0.37).astype(int)
print("orbital-fit windows:", _wm, flush=True)
def orbfit(x):
    if WIN is None: return x.copy()
    out = x.copy(); po = 2 * np.pi * t / SIDDAY
    for w in np.unique(WIN):
        s_ = WIN == w
        if s_.sum() < 200: out[s_] = np.nan; continue
        A = np.column_stack([np.ones(s_.sum()), t[s_] - t[s_].mean()] + [f(n * po[s_]) for n in range(1, 9) for f in (np.cos, np.sin)])
        out[s_] = x[s_] - A @ np.linalg.lstsq(A, x[s_], rcond=None)[0]
    return out
xr = orbfit(x0); ok_ = np.isfinite(xr); print(f"orbital fit: {len(np.unique(WIN))} rotations, residual rms {np.nanstd(xr):.2e} vs raw-detrended", flush=True)
t, phic, x0, xr = t[ok_], phic[ok_], x0[ok_], xr[ok_]; WIN = None if WIN is None else WIN[ok_]
# DOPPLER_PREREG Amendment 1: true synodic phase via the ephemeris (not mean motion), plus SIDEREAL twins.
W_CARR, W_EQ, W_CORE = 14.1844, 14.713, 430e-9 * 86400 * 360
RATE = {"carr": 1 / 27.2753, "eq": (W_EQ - 0.9856) / 360.0, "core": (W_CORE - 0.9856) / 360.0,
        "carrS": W_CARR / 360.0, "eqS": W_EQ / 360.0, "coreS": W_CORE / 360.0}
BASE = {"carr": phic, "eq": phic + (W_EQ - W_CARR) * t / 360.0, "core": phic + (W_CORE - W_CARR) * t / 360.0,
        "carrS": t * RATE["carrS"], "eqS": t * RATE["eqS"], "coreS": t * RATE["coreS"]}
if _o.environ.get("DRYRUN") == "1":
    _, _dix = np.unique(np.floor(t).astype(np.int64), return_inverse=True); DRYSEED = int(_o.environ.get("D6_DRYSEED", "1")); _U = np.random.default_rng(DRYSEED).uniform(0, 1, _dix.max() + 1)[_dix]
    BASE = {c: b + _U for c, b in BASE.items()}; print(f"DRYRUN seed {DRYSEED}: every clock gets a random phase per UT day (null by construction)", flush=True)
KS = np.arange(8, int(__import__("os").environ.get("FOLD_KMAX", "512")) + 1); M = 2048; J = np.concatenate([np.arange(-60, -4), np.arange(5, 61)])
rng = np.random.default_rng(11); SC = np.concatenate([[1.0], 1 + rng.choice([-1, 1], 40) * rng.uniform(0.015, 0.025, 40)])
NMT = int(_o.environ.get("D6_NMAXT", "1000")); _r12 = np.random.default_rng(12)                          # C3 (as M1)
SC_MT = 1 + _r12.choice([-1, 1], NMT) * _r12.uniform(0.015, 0.025, NMT)
DRY = _o.environ.get("DRYRUN") == "1"
TOL = 2.0 / (t[-1] - t[0]); NOTCH = 1.5 / 27.2753
def runmean(tt, x, W):
    c = np.concatenate([[0], np.cumsum(x)]); lo = np.searchsorted(tt, tt - W / 2); hi = np.searchsorted(tt, tt + W / 2, side="right")
    return (c[hi] - c[lo]) / np.maximum(hi - lo, 1)
Y = {10.0: xr - runmean(t, xr, 10.0), 1.0: xr - runmean(t, xr, 1.0)}
def tests(c, s, y=None, only=None):
    out = []
    for W, sel in ((10.0, KS * RATE[c] < 1.0), (1.0, KS * RATE[c] >= 1.0)):      # period > 1 d <-> frequency < 1 c/d
        ks = KS[sel] if only is None else np.array([only]) if (only * RATE[c] < 1.0) == (W == 10.0) else np.array([], int)
        if not len(ks): continue
        yy = Y[W] if y is None else y[W]; ph = BASE[c] * s; ph = ph - ph.min(); Phi = int(math.floor(ph.max())); keep = ph < Phi
        yk = yy[keep]; yk = yk - yk.mean()                                                                # C1
        S = np.bincount(np.floor(ph[keep] * M).astype(np.int64), weights=yk, minlength=Phi * M)
        P = np.abs(np.fft.rfft(S))**2 / keep.sum(); m = ks * Phi; idx = m[:, None] + J[None, :]
        ok = (idx % Phi != 0) & (idx > 0) & (idx < len(P)); null = np.where(ok, P[np.clip(idx, 0, len(P) - 1)], 0).sum(1) / ok.sum(1)
        n = ok.sum(1); r = P[m] / null; p = (1 + r / n) ** (-n.astype(float))
        out += list(zip(ks, p, ks * s * RATE[c]))
    return out
def orbital(f): n = round(f * SIDDAY); return n >= 1 and abs(f - n / SIDDAY) < max(TOL, NOTCH)
def daynotch(f): return f >= 0.5 and abs(f - round(f)) < TOL                                                   # C2
def counted(f, L): return not orbital(f) and not daynotch(f) and not (len(L) and np.min(np.abs(L - f)) < TOL)
allres = {c: [tests(c, s) for s in SC] for c in RATE}
lines = lambda excl: np.array([f for c in RATE for si in range(1, len(SC)) if si != excl for k, p, f in allres[c][si] if p < 1e-4])
L = lines(None)
kept = [(c, k, p, f) for c in RATE for k, p, f in allres[c][0] if counted(f, L)]
nday = sum(1 for c in RATE for k, p, f in allres[c][0] if daynotch(f) and not orbital(f))
thr = 0.01 / len(kept); P = np.array([q[2] for q in kept])
print(f"Dopplergram disc mean, orbital signal removed: {len(t)} frames; {len(kept)} tests counted ({nday} removed by the C2 solar-day notch); Bonferroni p < {thr:.2e}; null p<0.01 {100*np.mean(P<0.01):.2f}%, p<1e-3 {100*np.mean(P<1e-3):.3f}%")
for c, k, p, f in sorted(kept, key=lambda q: q[2])[:6]:
    print(f"  {c:5s} k={k:3d}  period {24/f:7.2f} h  p {p:.2e}  {'DETECTION' if p < thr else ''}")
fires = 0; wmin = []
for sj in range(1, len(SC)):
    Lj = lines(sj); mp = min([p for c in RATE for k, p, f in allres[c][sj] if counted(f, Lj)] + [1])
    fires += mp < thr; wmin.append(mp)
print(f"leave-one-out calibration: {fires}/40 wrong clocks fire")
wmin = np.sort(np.array(wmin)); thr_emp = min(thr, wmin[1]); thr_reg = thr_emp if fires > 1 else thr
mT = np.sort([min([p for c in RATE for k, p, f in tests(c, s) if counted(f, L)] + [1.0]) for s in SC_MT])       # C3
THR_MT = float(mT[max(int(round(0.01 * NMT)) - 1, 0)]); THR_DEC = min(THR_MT, thr_emp) if fires > 1 else THR_MT
truemin = float(P.min()); rank = int(np.sum(mT < truemin)); nH = 0
for j_, p_ in enumerate(np.sort(P)):
    if p_ <= min(0.01 / (len(P) - j_), THR_DEC): nH += 1
    else: break
print(f"D6 THRESHOLDS: registered rule {thr_reg:.3e} ({'empirical' if fires > 1 else 'Bonferroni'}; {fires}/40 fire; wrong-clock minima {', '.join(f'{x:.1e}' for x in wmin[:3])}); "
      f"max-T {THR_MT:.3e} (lowest {mT[0]:.1e}, median {np.median(mT):.1e}); DECISION {THR_DEC:.3e}; true-clock min counted p {truemin:.3e} (rank {rank} of {NMT}); "
      f"passing: decision {int(np.sum(P < THR_DEC))}, Bonferroni {int(np.sum(P < thr))}, Holm {nH}; max-T clocks below the registered threshold {int(np.sum(mT < thr_reg))}/{NMT}", flush=True)
np.savez_compressed(OUTP, P=P, meta=np.array([f"{c},{k}" for c, k, p, f in kept]), wmin=wmin, thr=thr, thr_emp=thr_emp, thr_reg=thr_reg, fires=fires,
                    mT=mT, THR_MT=THR_MT, THR_DEC=THR_DEC, truemin=truemin, rank=rank, SC=SC, SC_MT=SC_MT, dry=DRY, dryseed=DRYSEED if DRY else -1)
if DRY or _o.environ.get("D6_NOINJ") == "1": sys.exit(0)
INJ = []
r2 = np.random.default_rng(3)
def knear(c, P_h): return int(KS[np.argmin(np.abs(24.0 / (KS * RATE[c]) - P_h))])
for c, kinj in [("carr", 128), ("carr", 250)] + [(c, knear(c, 5.1)) for c in RATE if c != "carr"]:   # every clock family
    for eps in [float(e) for e in _o.environ.get("FOLD_EPS", "0.01,0.03,0.1,0.3,1").split(",")]:
        ps_ = []
        for _ in range(5):
            xi = orbfit(x0 + eps * np.sign(np.sin(2 * math.pi * kinj * BASE[c] + r2.uniform(0, 2 * math.pi))))
            yi = {10.0: xi - runmean(t, xi, 10.0), 1.0: xi - runmean(t, xi, 1.0)}
            ps_.append(float(tests(c, 1.0, y=yi, only=kinj)[0][1]))
        INJ.append((c, kinj, eps, ps_)); ps_ = np.array(ps_)
        print(f"  injection {eps:g} m/s square wave (before the orbital fit) at {c} k={kinj} ({24/(kinj*RATE[c]):.1f} h): "
              f"recovered at DECISION {int(np.sum(ps_ < THR_DEC))}/5, at registered {int(np.sum(ps_ < thr_reg))}/5", flush=True)
np.save(OUTP.replace(".npz", "_inj.npy"), np.array(INJ, dtype=object), allow_pickle=True)
