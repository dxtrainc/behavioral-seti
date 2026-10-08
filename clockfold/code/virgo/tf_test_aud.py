#!/usr/bin/env python3
"""[ERRATUM RERUN copy, ERRATUM_CLOCKS_PREREG.txt: true-orbit synodic + sidereal clocks, injections on carr/eq/eqS] Helioseismic transfer function test, as TRANSFER_FN_PREREG.txt (sha256 c96686f6..., 2026-09-28T14:18).
Usage: tf_test.py   (run in ~/virgo; needs ~/radio for fold_norp_pmode.py and carrington.py)"""
import os, sys, math, time, numpy as np
from astropy.io import fits
from scipy.fft import next_fast_len
sys.argv = ["fold_norp_pmode.py", os.path.expanduser("~/radio/red"), "8"]
sys.path.insert(0, os.path.expanduser("~/radio"))
import fold_norp_pmode as F
from carrington import L0_deg
BAND = (2.4e-3, 3.9e-3); DT = 60.0; ALPHA = 0.01
D2010 = lambda s: (np.datetime64(s) - np.datetime64("2010-01-01T00:00:00")).astype("timedelta64[ms]").astype(float) / 86400e3
V0 = D2010("1996-01-23T00:00:04.460"); G0 = D2010("1996-04-11T00:00:00"); TSPLIT = D2010("2009-01-01T00:00:00")
import sys as _s, os as _o; _s.path.insert(0, _o.path.expanduser("~/radio")); import clocks_true as CT
RATE = dict(CT.RATE)   # ERRATUM_CLOCKS_PREREG: true-orbit synodic + sidereal clocks
rng = np.random.default_rng(11); SC = np.concatenate([[1.0], 1 + rng.choice([-1, 1], 40) * rng.uniform(0.015, 0.025, 40)])
M = 16384; J = np.concatenate([np.arange(-60, -4), np.arange(5, 61)])
def runmean(tt, x, W):
    c = np.concatenate([[0], np.cumsum(x)]); lo = np.searchsorted(tt, tt - W / 2); hi = np.searchsorted(tt, tt + W / 2, side="right")
    return (c[hi] - c[lo]) / np.maximum(hi - lo, 1)
def analytic(x, valid):
    x0 = np.where(valid, x - np.mean(x[valid]), 0.0); n = len(x0); nf = next_fast_len(n); f = np.fft.fftfreq(nf, DT)
    w = np.clip(np.minimum((np.abs(f) - BAND[0]) / 2e-4 + 0.5, (BAND[1] - np.abs(f)) / 2e-4 + 0.5), 0, 1)
    X = np.fft.fft(x0, nf) * w; X[f < 0] = 0; X[f > 0] *= 2; return np.fft.ifft(X)[:n]
# ---------------- data ----------------
t0 = time.time()
spm = {c: fits.open(f"VIRGO-SPM-{c}-L2-MISSIONLONG.fits")[0].data for c in ("GREEN", "RED", "BLUE")}
tV = V0 + spm["GREEN"][:, 0] / 86400.0
g20 = fits.open("GOLF_26y_MEAN.fits")[0].data.astype(float)
# gaps: zeros, AND filler (2002-11/12 carries a constant -9.3e-8 m/s for ~10 d): |v| < 1e-3 m/s or equal to both neighbours
const = np.zeros(len(g20), bool); const[1:-1] = (g20[1:-1] == g20[:-2]) & (g20[1:-1] == g20[2:])
ggap = (g20 == 0) | (np.abs(g20) < 1e-3) | const
j = np.round((tV - G0) * 86400 / 20.0).astype(np.int64); inr = (j >= 1) & (j < len(g20) - 1)
tV = tV[inr]; j = j[inr]
vok = ~(ggap[j - 1] | ggap[j] | ggap[j + 1]); V = (g20[j - 1] + g20[j] + g20[j + 1]) / 3.0
I = {c: spm[c][inr, 1] for c in spm}
print(f"grid {len(tV)} x 60 s, {tV[0]:.1f} to {tV[-1]:.1f} d since 2010; GOLF valid {vok.mean():.3f}", flush=True)
Va = analytic(V, vok)
def transfer(Ic, Iok, Vok=vok):
    both = Iok & Vok; near = np.convolve((~both).astype(float), np.ones(31), mode="same") > 0; ok = both & ~near
    Ia = analytic(Ic, Iok); c = Ia * np.conj(Va); w = np.abs(Va)**2
    t = tV[ok]; u = c[ok] / runmean(t, w[ok], 1.0); H0 = c[ok].sum() / w[ok].sum()
    rot = np.exp(-1j * np.angle(H0)); return t, (u * rot).real, (u * rot).imag, H0, ok, Ia
Iok = {c: np.isfinite(I[c]) for c in I}
t, a, q, H0, OK, IaG = transfer(np.where(Iok["GREEN"], I["GREEN"], 0), Iok["GREEN"])
Hs = np.abs(H0)
# positive control: significance of H0 from its scatter across days
day = np.floor(t).astype(np.int64); ud, inv = np.unique(day, return_inverse=True)
Hd = (np.bincount(inv, weights=a) + 1j * np.bincount(inv, weights=q)) / np.bincount(inv)
print(f"POSITIVE CONTROL: transfer function GREEN |H0| = {Hs:.3f} ppm per m/s, phase {math.degrees(np.angle(H0)):.1f} deg; "
      f"daily in-phase mean {Hd.real.mean():.3f} +- {Hd.real.std()/math.sqrt(len(Hd)):.4f} ({Hd.real.mean()/(Hd.real.std()/math.sqrt(len(Hd))):.0f} sigma), {len(Hd)} days", flush=True)
for c in ("RED", "BLUE"):
    _, _, _, Hc, _, _ = transfer(np.where(Iok[c], I[c], 0), Iok[c]); print(f"   {c}: |H0| {abs(Hc):.3f} ppm per m/s, phase {math.degrees(np.angle(Hc)):.1f} deg")
# ---------------- Part A: rotation clocks ----------------
def ks_for(c): k = np.arange(8, 4001); P = 1 / (k * RATE[c]); return k[(P < 3.5) & (P >= 20 / 1440)]
def phases(tt):
    L0 = L0_deg(tt); frac = (-L0 / 360.0) % 1.0; phic = frac + np.round(tt / 27.2753 - frac)
    return CT.bases(tt, phic - phic[0])
def spec(y, ph):
    ph = ph - ph.min(); Phi = int(math.floor(ph.max())); keep = ph < Phi
    S = np.bincount(np.floor(ph[keep] * M).astype(np.int64), weights=y[keep], minlength=Phi * M)
    return np.abs(np.fft.rfft(S))**2 / keep.sum(), Phi
def testsA(Y, ph, ks, rate):
    ok_, op = [], []
    for W, sel in ((10.0, ks * rate < 1.0), (1.0, ks * rate >= 1.0)):
        kk = ks[sel]
        if not len(kk): continue
        P, Phi = spec(Y[W], ph); m = kk * Phi; idx = m[:, None] + J[None, :]
        okm = (idx % Phi != 0) & (idx > 0) & (idx < len(P)); null = np.where(okm, P[np.clip(idx, 0, len(P) - 1)], 0).sum(1) / okm.sum(1)
        n = okm.sum(1); r = P[m] / null; ok_.append(kk); op.append((1 + r / n) ** (-n.astype(float)))
    return np.concatenate(ok_), np.concatenate(op)
def detr(tt, x): return {10.0: x - runmean(tt, x, 10.0), 1.0: x - runmean(tt, x, 1.0)}
B = phases(t); SER = {"a": detr(t, a), "q": detr(t, q)}
RES = {(s, c): [testsA(SER[s], B[c] * sc, ks_for(c), RATE[c]) for sc in SC] for s in SER for c in RATE}
print(f"[A] folds done {time.time()-t0:.0f} s", flush=True)
TOL = 2.0 / (t[-1] - t[0])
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
        out += [(s, c, int(k), float(pp), float(ff)) for k, pp, ff, b in zip(ks, p, f, bad) if not b]
    return out
keptA = countedA(0, linesA(None)); thrA = ALPHA / len(keptA); PA = np.array([x[3] for x in keptA])
print(f"[A] tests counted {len(keptA)}; Bonferroni p < {thrA:.2e}; null check p<0.01 {100*np.mean(PA<0.01):.2f}%  p<1e-3 {100*np.mean(PA<1e-3):.3f}%")
for x in sorted(keptA, key=lambda x: x[3])[:6]: print(f"    {x[0]} {x[1]:4s} k={x[2]:4d} period {1440/x[4]:7.1f} min  p {x[3]:.2e}  {'PASSES' if x[3] < thrA else ''}")
wA = sorted(min(x[3] for x in countedA(si, linesA(si))) for si in range(1, len(SC))); fA = sum(w < thrA for w in wA)
print(f"[A] leave-one-out: {fA}/40 wrong clocks fire; lowest {', '.join(f'{w:.1e}' for w in wA[:3])}")
if fA > 1: thrA = min(thrA, wA[1]); print(f"[A] EMPIRICAL threshold {thrA:.2e} (pre-registered rule)")
SKIP = lambda f: False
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
lead = min(keptA, key=lambda x: x[3])
for msk, lab in ((t < TSPLIT, "1996-2008"), (t >= TSPLIT, "2009-2022")):
    tt = t[msk]; Bh = phases(tt); s_ = a[msk] if lead[0] == "a" else q[msk]
    ks, p = testsA(detr(tt, s_), Bh[lead[1]], np.array([lead[2]]), RATE[lead[1]]); print(f"[A] leading {lead[:3]}, {lab}: p {p[0]:.1e}")
r2 = np.random.default_rng(3); IG = np.where(Iok["GREEN"], I["GREEN"], 0.0); IbpG = IaG.real
for cI in CT.INJ:
  kI = CT.k_same(cI, 128)
  for eps in (0.01, 0.03, 0.1, 0.3):
      hit = 0
      for _ in range(5):
          g = (np.sin(2 * np.pi * kI * phases(tV)[cI] + r2.uniform(0, 6.28)) > 0).astype(float)
          tt, aa, qq, _, _, _ = transfer(IG + eps * g * IbpG, Iok["GREEN"])
          ks, p = testsA(detr(tt, aa), phases(tt)[cI], np.array([kI]), RATE[cI]); hit += p[0] < thrA
      print(f"[A] injection: intensity response keyed on/off by {eps:.0%} at {cI} k={kI} (5.1 h): recovered {hit}/5", flush=True)
# ---------------- Part B: p-mode clock ----------------
tg, phm, gapm = F.golf_full("MEAN"); _, _, g1 = F.golf_full("PM1"); _, _, g2 = F.golf_full("PM2"); gp = gapm | g1 | g2
def pclock(tt):
    idx = np.clip(np.round((tt - tg[0]) * 86400 / F.DTG).astype(np.int64), 0, len(tg) - 1); return np.interp(tt, tg, phm), ~gp[idx]
psi, pok = pclock(t); tb = t[pok]; psb = psi[pok]
Pmean = (tb[-1] - tb[0]) * 86400 / (psb[-1] - psb[0]); KS = list(range(2, 23))
SB = {"a": a[pok] - runmean(tb, a[pok], 0.25), "q": q[pok] - runmean(tb, q[pok], 0.25)}
DEL = np.concatenate([[0.0], SC[1:] - 1])
RB = {(s, d): [(k, r, p, (1 + d) / (k * Pmean)) for k, r, p in F.fold(SB[s], psb * (1 + d), KS)] for s in SB for d in DEL}
TOLB = 2.0 / ((tb[-1] - tb[0]) * 86400)
def linesB(excl):
    L = {}
    for (s, d), rr in RB.items():
        if d == 0 or d == excl: continue
        L.setdefault(s, []).extend(f for k, r, p, f in rr if p < 1e-4)
    return {s: np.array(v) for s, v in L.items()}
def countedB(d0, L):
    return [(s, k, p) for (s, d), rr in RB.items() if d == d0 for k, r, p, f in rr
            if not (len(L.get(s, [])) and np.min(np.abs(L[s] - f)) < TOLB)]
keptB = countedB(0.0, linesB(None)); thrB = ALPHA / len(keptB); PB = np.array([x[2] for x in keptB])
print(f"[B] tests counted {len(keptB)}; Bonferroni p < {thrB:.2e}; null check p<0.01 {100*np.mean(PB<0.01):.2f}%")
for x in sorted(keptB, key=lambda x: x[2])[:6]: print(f"    {x[0]} k={x[1]:2d} bit {x[1]*Pmean/60:6.1f} min  p {x[2]:.2e}  {'PASSES' if x[2] < thrB else ''}")
wB = sorted(min(x[2] for x in countedB(d, linesB(d))) for d in DEL[1:]); fB = sum(w < thrB for w in wB)
print(f"[B] leave-one-out: {fB}/40 wrong clocks fire; lowest {', '.join(f'{w:.1e}' for w in wB[:3])}")
if fB > 1: thrB = min(thrB, wB[1]); print(f"[B] EMPIRICAL threshold {thrB:.2e} (pre-registered rule)")
for eps in (0.01, 0.03, 0.1, 0.3):
    hit = 0
    for _ in range(5):
        psV, _ = pclock(tV); g = (np.sin(2 * np.pi * psV / 4 + r2.uniform(0, 6.28)) > 0).astype(float)
        tt, aa, qq, _, _, _ = transfer(IG + eps * g * IbpG, Iok["GREEN"]); ps2, po2 = pclock(tt)
        s_ = aa[po2] - runmean(tt[po2], aa[po2], 0.25); r_ = [x for x in F.fold(s_, ps2[po2], [4]) if x[0] == 4]
        hit += bool(r_) and r_[0][2] < thrB
    print(f"[B] injection: intensity response keyed on/off by {eps:.0%} at p-mode k=4 (~21 min): recovered {hit}/5", flush=True)
print(f"DONE {time.time()-t0:.0f} s")
