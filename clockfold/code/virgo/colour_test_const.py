#!/usr/bin/env python3
"""[TEST 24 CONSTANT-CLOCK copy (TEST24_CONSTCLOCK_PREREG + Amendment 1): clocks_const replaces clocks_true] [ERRATUM RERUN copy, ERRATUM_CLOCKS_PREREG.txt: true-orbit synodic + sidereal clocks, injections on carr/eq/eqS] Colour test, Parts A and B, as COLOUR_PREREG.txt (sha256 d5e5dd88..., 2026-09-28T20:32). VIRGO SPM colour ratios
(G-R primary; B-G, B-R) folded on the rotation clocks (A) and on the GOLF p-mode clock (B). Machinery of tf_test.py.
Usage: colour_test.py   (run in ~/virgo)"""
import os, sys, math, time, numpy as np
from astropy.io import fits
from multiprocessing import Pool
sys.argv = ["fold_norp_pmode.py", os.path.expanduser("~/radio/red"), "8"]
sys.path.insert(0, os.path.expanduser("~/radio"))
import fold_norp_pmode as F
from carrington import L0_deg
ALPHA = 0.01
D2010 = lambda s: (np.datetime64(s) - np.datetime64("2010-01-01T00:00:00")).astype("timedelta64[ms]").astype(float) / 86400e3
V0 = D2010("1996-01-23T00:00:04.460"); TSPLIT = D2010("2009-01-01T00:00:00")
import sys as _s, os as _o; _s.path.insert(0, _o.path.expanduser("~/radio")); import clocks_const as CT
RATE = dict(CT.RATE)   # ERRATUM_CLOCKS_PREREG: true-orbit synodic + sidereal clocks
rng = np.random.default_rng(11); SC = np.concatenate([[1.0], 1 + rng.choice([-1, 1], 40) * rng.uniform(0.015, 0.025, 40)])
M = 16384; J = np.concatenate([np.arange(-60, -4), np.arange(5, 61)])
EPS = (0.03, 0.1, 0.3, 1.0, 3.0)
PAIRS = {"G-R": ("GREEN", "RED"), "B-G": ("BLUE", "GREEN"), "B-R": ("BLUE", "RED")}
def runmean(tt, x, W):
    c = np.concatenate([[0], np.cumsum(x)]); lo = np.searchsorted(tt, tt - W / 2); hi = np.searchsorted(tt, tt + W / 2, side="right")
    return (c[hi] - c[lo]) / np.maximum(hi - lo, 1)
def ks_for(c): return CT.ks_between(c, 20 / 1440, 3.5)
RATE = {c: RATE[c] for c in list(RATE) if len(ks_for(c))}
def phases(tt):
    L0 = L0_deg(tt); frac = (-L0 / 360.0) % 1.0; phic = frac + np.round(tt / 27.2753 - frac)
    return CT.bases(tt, phic - phic[0])
def spec(y, ph, M):
    ph = ph - ph.min(); Phi = int(math.floor(ph.max())); keep = ph < Phi
    S = np.bincount(np.floor(ph[keep] * M).astype(np.int64), weights=y[keep], minlength=Phi * M)
    return np.abs(np.fft.rfft(S))**2 / keep.sum(), Phi
def testsA(Y, ph, ks, rate):
    ok_, op = [], []
    for W, sel in ((10.0, ks * rate < 1.0), (1.0, ks * rate >= 1.0)):
        kk = ks[sel]
        if not len(kk): continue
        P, Phi = spec(Y[W], ph, CT.M_ks(ks)); m = kk * Phi; idx = m[:, None] + J[None, :]
        okm = (idx % Phi != 0) & (idx > 0) & (idx < len(P)); null = np.where(okm, P[np.clip(idx, 0, len(P) - 1)], 0).sum(1) / okm.sum(1)
        n = okm.sum(1); r = P[m] / null; ok_.append(kk); op.append((1 + r / n) ** (-n.astype(float)))
    return np.concatenate(ok_), np.concatenate(op)
def detr(tt, x): return {10.0: x - runmean(tt, x, 10.0), 1.0: x - runmean(tt, x, 1.0)}
def thermal(f): return f > 1.0 and abs(f - 2 * round(f / 2)) < 0.01           # a priori notch: multiples of 2 c/d (720 min)
# ---------------- data ----------------
t0 = time.time()
spm = {c: fits.open(f"VIRGO-SPM-{c}-L2-MISSIONLONG.fits")[0].data for c in ("GREEN", "RED", "BLUE")}
tV = V0 + spm["GREEN"][:, 0] / 86400.0; I = {c: spm[c][:, 1].astype(float) for c in spm}
def ratios(Ic):
    out = {}
    for s, (a, b) in PAIRS.items():
        ok = np.isfinite(Ic[a]) & np.isfinite(Ic[b]); out[s] = (tV[ok], (Ic[a] - Ic[b])[ok])
    return out
R0 = ratios(I)
for s, (tt, yy) in R0.items(): print(f"{s}: {len(tt)} samples ({len(tt)/len(tV):.3f} of grid), {tt[0]:.1f} to {tt[-1]:.1f} d since 2010, rms {np.std(yy):.1f} ppm", flush=True)
B0 = {s: phases(tt) for s, (tt, yy) in R0.items()}; D0 = {s: detr(tt, yy) for s, (tt, yy) in R0.items()}
# ---------------- Part A ----------------
def jobA(args):
    s, c = args; return (s, c), [testsA(D0[s], B0[s][c] * sc, ks_for(c), RATE[c]) for sc in SC]
with Pool(9) as pool: RES = dict(pool.map(jobA, [(s, c) for s in PAIRS for c in RATE]))
print(f"[A] folds done {time.time()-t0:.0f} s", flush=True)
TOL = 2.0 / (tV[-1] - tV[0])
def linesA(excl):
    L = {}
    for (s, c), rr in RES.items():
        for si in range(1, len(SC)):
            if si == excl: continue
            ks, p = rr[si]; L.setdefault(s, []).extend((ks * SC[si] * RATE[c])[p < 1e-4])
    return {s: np.array(v) for s, v in L.items()}
def countedA(si, L):
    out = []
    for (s, c), rr in RES.items():
        ks, p = rr[si]; f = ks * SC[si] * RATE[c]; Ls = L.get(s, np.array([]))
        bad = (np.min(np.abs(Ls[:, None] - f[None, :]), 0) < TOL) if len(Ls) else np.zeros(len(f), bool)
        out += [(s, c, int(k), float(pp), float(ff)) for k, pp, ff, b in zip(ks, p, f, bad) if not b and not thermal(ff)]
    return out
keptA = countedA(0, linesA(None)); thrA = ALPHA / len(keptA); PA = np.array([x[3] for x in keptA])
print(f"[A] tests counted {len(keptA)}; Bonferroni p < {thrA:.2e}; null check p<0.01 {100*np.mean(PA<0.01):.2f}%  p<1e-3 {100*np.mean(PA<1e-3):.3f}%")
for x in sorted(keptA, key=lambda x: x[3])[:8]: print(f"    {x[0]} {x[1]:4s} k={x[2]:4d} period {1440/x[4]:7.1f} min  p {x[3]:.2e}  {'PASSES' if x[3] < thrA else ''}")
wA = sorted(min(x[3] for x in countedA(si, linesA(si))) for si in range(1, len(SC))); fA = sum(w < thrA for w in wA)
print(f"[A] leave-one-out: {fA}/40 wrong clocks fire; lowest {', '.join(f'{w:.1e}' for w in wA[:3])}")
if fA > 1: thrA = min(thrA, wA[1]); print(f"[A] EMPIRICAL threshold {thrA:.2e} (pre-registered rule)")
SKIP = thermal
# ---- MASKED_CANDIDATE_PREREG.txt (Test 26), Part A: true-clock tests removed by the wrong-clock line mask
LPA = {}
for (s_, c_), rr in RES.items():
    for si in range(1, len(SC)):
        ks_, p_ = rr[si]; f_ = ks_ * SC[si] * RATE[c_]; sel = p_ < 1e-4; LPA.setdefault(s_, []).extend(zip(f_[sel], p_[sel]))
nmask = 0; flagged = []
for (s_, c_), rr in RES.items():
    ks_, p_ = rr[0]; f_ = ks_ * RATE[c_]; L_ = LPA.get(s_, [])
    if not L_: continue
    LF = np.array([a for a, b in L_]); LPv = np.array([b for a, b in L_])
    for k_, pp, ff in zip(ks_, p_, f_):
        if pp >= thrA or SKIP(ff): continue
        near = np.abs(LF - ff) < TOL
        if not near.any(): continue
        nmask += 1; lmin = LPv[near].min()
        if pp <= 1e-3 * lmin: flagged.append((s_, c_, int(k_), float(pp), float(ff), float(lmin)))
print(f"MASKED (Test 26) [A]: {nmask} true tests below the threshold ({thrA:.1e}) were removed by the line mask; masked candidates (>= 1e3 stronger than the masking line): {len(flagged)}", flush=True)
for s_, c_, k_, pp, ff, lmin in sorted(flagged, key=lambda x: x[3])[:10]:
    print(f"  MASKED CANDIDATE {s_} {c_:5s} k={k_:4d} period {1440/ff:7.1f} min  p {pp:.1e}  (masking line p {lmin:.1e})", flush=True)
lead = min(keptA, key=lambda x: x[3]); s_, c_, k_ = lead[:3]
for o in PAIRS:
    ks, p = RES[(o, c_)][0]; i = np.flatnonzero(ks == k_); print(f"[A] leading {c_} k={k_} in {o}: p {p[i[0]]:.1e}")
tt, yy = R0[s_]
for msk, lab in ((tt < TSPLIT, "1996-2008"), (tt >= TSPLIT, "2009-2023")):
    ks, p = testsA(detr(tt[msk], yy[msk]), phases(tt[msk])[c_], np.array([k_]), RATE[c_]); print(f"[A] leading {lead[:3]}, {lab}: p {p[0]:.1e}", flush=True)
r2 = np.random.default_rng(3); BV = phases(tV)
for cI in CT.INJ:
 for kin0 in (128, 1000):
  kin = CT.k_same(cI, kin0)
  for eps in EPS:
      hit = 0
      for _ in range(5):
          g = np.sign(np.sin(2 * np.pi * kin * BV[cI] + r2.uniform(0, 2 * np.pi)))
          Ii = dict(I); Ii["GREEN"] = I["GREEN"] + eps * g; tt, yy = ratios(Ii)["G-R"]
          ks, p = testsA(detr(tt, yy), phases(tt)[cI], np.array([kin]), RATE[cI]); hit += p[0] < thrA
      print(f"[A] injection: {eps:g} ppm square wave in raw GREEN at {cI} k={kin} ({1440/(kin*RATE[cI]):.0f} min), on G-R: recovered {hit}/5", flush=True)
print('TEST 24: Part A only (constant clocks replace the rotation clocks; the p-mode clock is not part of Test 24)'); sys.exit(0)
# ---------------- Part B ----------------
tg, phm, gapm = F.golf_full("MEAN"); _, _, g1 = F.golf_full("PM1"); _, _, g2 = F.golf_full("PM2"); gp = gapm | g1 | g2
def pclock(tt):
    idx = np.clip(np.round((tt - tg[0]) * 86400 / F.DTG).astype(np.int64), 0, len(tg) - 1)
    inr = (tt >= tg[0]) & (tt <= tg[-1]); return np.interp(tt, tg, phm), ~gp[idx] & inr
KS = list(range(2, 23)); DEL = np.concatenate([[0.0], SC[1:] - 1]); SB, PS, TB = {}, {}, {}
for s, (tt, yy) in R0.items():
    psi, pok = pclock(tt); TB[s] = tt[pok]; PS[s] = psi[pok]; SB[s] = yy[pok] - runmean(tt[pok], yy[pok], 0.25)
Pmean = (TB["G-R"][-1] - TB["G-R"][0]) * 86400 / (PS["G-R"][-1] - PS["G-R"][0])
print(f"[B] p-mode clock: mean cycle {Pmean:.1f} s; samples {', '.join(f'{s} {len(TB[s])}' for s in SB)}", flush=True)
for s in SB:
    r1 = F.fold(SB[s], PS[s], [1]); print(f"[B] POSITIVE CONTROL k=1 (the oscillation, not counted) {s}: " + (f"r {r1[0][1]:.1f}, p {r1[0][2]:.1e}" if r1 else "n/a"), flush=True)
def jobB(args):
    s, d = args; return (s, d), [(k, r, p, (1 + d) / (k * Pmean)) for k, r, p in F.fold(SB[s], PS[s] * (1 + d), KS)]
with Pool(16) as pool: RB = dict(pool.map(jobB, [(s, d) for s in SB for d in DEL]))
TOLB = 2.0 / ((TB["G-R"][-1] - TB["G-R"][0]) * 86400)
def linesB(excl):
    L = {}
    for (s, d), rr in RB.items():
        if d == 0 or d == excl: continue
        L.setdefault(s, []).extend(f for k, r, p, f in rr if p < 1e-4)
    return {s: np.array(v) for s, v in L.items()}
def countedB(d0, L):
    return [(s, k, p) for (s, d), rr in RB.items() if d == d0 for k, r, p, f in rr if not (len(L.get(s, [])) and np.min(np.abs(L[s] - f)) < TOLB)]
keptB = countedB(0.0, linesB(None)); thrB = ALPHA / len(keptB); PB = np.array([x[2] for x in keptB])
print(f"[B] tests counted {len(keptB)}; Bonferroni p < {thrB:.2e}; null check p<0.01 {100*np.mean(PB<0.01):.2f}%")
for x in sorted(keptB, key=lambda x: x[2])[:6]: print(f"    {x[0]} k={x[1]:2d} bit {x[1]*Pmean/60:6.1f} min  p {x[2]:.2e}  {'PASSES' if x[2] < thrB else ''}")
wB = sorted(min(x[2] for x in countedB(d, linesB(d))) for d in DEL[1:]); fB = sum(w < thrB for w in wB)
print(f"[B] leave-one-out: {fB}/40 wrong clocks fire; lowest {', '.join(f'{w:.1e}' for w in wB[:3])}")
if fB > 1: thrB = min(thrB, wB[1]); print(f"[B] EMPIRICAL threshold {thrB:.2e} (pre-registered rule)")
leadB = min(keptB, key=lambda x: x[2]); tt = TB[leadB[0]]
for msk, lab in ((tt < TSPLIT, "1996-2008"), (tt >= TSPLIT, "2009-2022")):
    r_ = F.fold(SB[leadB[0]][msk], PS[leadB[0]][msk], [leadB[1]]); print(f"[B] leading {leadB[0]} k={leadB[1]}, {lab}: p {r_[0][2]:.1e}" if r_ else f"[B] {lab}: n/a")
psV, _ = pclock(tV)
for eps in EPS:
    hit = 0
    for _ in range(5):
        g = np.sign(np.sin(2 * np.pi * psV / 4 + r2.uniform(0, 2 * np.pi)))
        Ii = dict(I); Ii["GREEN"] = I["GREEN"] + eps * g; tt, yy = ratios(Ii)["G-R"]; ps2, po2 = pclock(tt)
        s2 = yy[po2] - runmean(tt[po2], yy[po2], 0.25); r_ = [x for x in F.fold(s2, ps2[po2], [4]) if x[0] == 4]
        hit += bool(r_) and r_[0][2] < thrB
    print(f"[B] injection: {eps:g} ppm square wave in raw GREEN at p-mode k=4 (~21 min), on G-R: recovered {hit}/5", flush=True)
print(f"DONE {time.time()-t0:.0f} s")
