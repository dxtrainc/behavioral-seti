#!/usr/bin/env python3
"""[D1 Amendment 4 copy: KF_DRY GOLF shift -1000.3 d] Clock-free preparation for Tests 10/11 (KEY_FAMILY_PREREG.txt Amendment 2). Runs on zeus.
Reads the per-antenna 451-channel 60-s total power (q2_2019/auto), applies the registered exclusions and cleaning, and
writes two standardised arrays (rotation part, p-mode part) plus the clock phases for the GPU fold.
Observing day = the continuous run at Owens Valley, split at 08:00 UT (local midnight), since the solar day there spans
~15-01 UT and a UT-midnight split would cut every run in two.
Injection (optional, BEFORE any cleaning): KF_INJ="keyindex,clock,k,eps,seed" adds eps * W_key(ch) * square(k * phase)
to the raw log power of every used channel of every antenna (multiplicative in power).
Usage: kf_prep.py AUTODIR CHAR.npz KEYS.npz OUT.npz   (env KF_INJ; KF_DRY=1 -> random phase per observing day)"""
import os, sys, glob, numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.expanduser("~/radio"))
import clocks_true as CT
from carrington import L0_deg
AD, CH, KEYS, OUT = sys.argv[1:5]; DRY = os.environ.get("KF_DRY") == "1"; INJ = os.environ.get("KF_INJ")
DSHIFT = -1000.3                         # D1 Amendment 4: dry p-mode null shifted BACKWARDS, inside GOLF (was +1000.3)
ANTS = list(range(14))
def load(f):
    z = np.load(f)
    if str(z["source"]) != "Sun": return None
    P = z["P"].astype(np.float32); ants = z["ants"]; full = np.full((P.shape[0], 16, 2, P.shape[3]), np.nan, np.float32)
    full[:, ants[ants < 16]] = P[:, ants < 16]; return z["t60"], full
files = sorted(glob.glob(os.path.join(AD, "IDB*.npz")))
with Pool(24) as pool: parts = [r for r in pool.map(load, files, chunksize=20) if r is not None]
t = np.concatenate([p[0] for p in parts]) - 2455197.5; X = np.concatenate([p[1] for p in parts])[:, ANTS]
o = np.argsort(t); t, X = t[o], X[o]; T = len(t)
C = np.load(CH); rfi, comp = C["rfi_frac"][ANTS], C["completeness"][ANTS]
glob_bad = np.nanmedian(C["rfi_frac"], (0, 1)) > 0.01
used = (comp > 0.5) & ~(rfi > 0.01) & ~glob_bad[None, None, :]          # (A, 2, 451)
L = np.log(np.where(X > 0, X, np.nan)); del X
day = np.floor(t - 8 / 24).astype(np.int64); ud, dix = np.unique(day, return_inverse=True)
# clock phases (the fold needs them; the cleaning does not)
L0 = L0_deg(t); fr = (-L0 / 360) % 1; phic = fr + np.round(t / 27.2753 - fr); BASE = CT.bases(t, phic - phic[0])
sys.argv = ["fold_norp_pmode.py", os.path.expanduser("~/radio/red"), "8"]; import fold_norp_pmode as F
tg, phm, gm = F.golf_full("MEAN"); _, _, g1 = F.golf_full("PM1"); _, _, g2 = F.golf_full("PM2"); gp = gm | g1 | g2
idx = np.clip(np.round((t - tg[0]) * 86400 / F.DTG).astype(np.int64), 0, len(tg) - 1)
psi = np.interp(t, tg, phm); pok = (t >= tg[0]) & (t <= tg[-1]) & ~gp[idx]
if DRY:
    U = np.random.default_rng(99).uniform(0, 1, len(ud))[dix]; BASE = {c: b + U for c, b in BASE.items()}
    psi = np.interp(t + DSHIFT, tg, phm); pok = (t + DSHIFT >= tg[0]) & (t + DSHIFT <= tg[-1]) & ~gp[np.clip(np.round((t + DSHIFT - tg[0]) * 86400 / F.DTG).astype(np.int64), 0, len(tg) - 1)]
if INJ:
    ki, clk, k, eps, seed = INJ.split(","); ki, k, eps, seed = int(ki), float(k), float(eps), int(seed)
    Kz = np.load(KEYS); Wk = (Kz["W"] if ki >= 0 else Kz["R"])[abs(ki) if ki >= 0 else -ki - 1]
    ph = psi / k if clk == "pmode" else k * BASE[clk]
    sq = np.sign(np.sin(2 * np.pi * (ph + np.random.default_rng(seed).uniform(0, 1)))).astype(np.float32)
    for a in range(len(ANTS)):
        for p in range(2):
            wz = np.where(used[a, p], Wk, 0.0); wz = np.where(used[a, p], wz - wz[used[a, p]].mean(), 0.0)   # zero-sum over used
            L[:, a, p, :] += (eps * sq[:, None] * wz[None, :]).astype(np.float32)
Lm = np.where(used[None], L, np.nan); del L
Lm -= np.nanmedian(Lm, axis=3, keepdims=True)                               # common mode per minute, ant, pol
A, P2, NC = Lm.shape[1:]; cols = Lm.reshape(T, -1)
def quad_per_day(Y):
    """remove a quadratic in time per observing day, per column (NaN-aware), vectorised over columns"""
    Yo = np.full_like(Y, np.nan)
    for d in range(len(ud)):
        s = dix == d; tt = t[s] - t[s].mean(); Yd = Y[s]; W_ = np.isfinite(Yd); Yz = np.where(W_, Yd, 0.0)
        V = np.stack([np.ones_like(tt), tt, tt * tt], 1)                        # (n, 3)
        G = np.einsum("ni,nj,nc->cij", V, V, W_.astype(np.float64))             # (cols, 3, 3)
        b = np.einsum("ni,nc->ci", V, Yz)                                      # (cols, 3)
        ok = W_.sum(0) >= 10; coef = np.zeros((Y.shape[1], 3))
        coef[ok] = np.linalg.solve(G[ok] + 1e-12 * np.eye(3), b[ok][..., None])[..., 0]
        Yo[s] = np.where(W_ & ok[None], Yd - V @ coef.T, np.nan)
    return Yo
def runmean_1h(Y):
    Yo = np.full_like(Y, np.nan); lo = np.searchsorted(t, t - 1 / 48); hi = np.searchsorted(t, t + 1 / 48, side="right")
    for c0 in range(0, Y.shape[1], 1500):
        Yc = Y[:, c0:c0 + 1500].astype(np.float64); Wc = np.isfinite(Yc); Z = np.where(Wc, Yc, 0.0)
        cs = np.vstack([np.zeros((1, Z.shape[1])), np.cumsum(Z, 0)]); cn = np.vstack([np.zeros((1, Z.shape[1])), np.cumsum(Wc, 0)])
        m = (cs[hi] - cs[lo]) / np.maximum(cn[hi] - cn[lo], 1); Yo[:, c0:c0 + 1500] = np.where(Wc, Yc - m, np.nan)
    return Yo
def standardise(Y):
    med = np.nanmedian(Y, 0); s = 1.4826 * np.nanmedian(np.abs(Y - med), 0); return ((Y - med) / np.where(s > 0, s, np.nan)).astype(np.float32)
Yrot = standardise(quad_per_day(cols.astype(np.float64))).reshape(T, A, P2, NC)
Ypm = standardise(runmean_1h(cols)).reshape(T, A, P2, NC)
np.savez(OUT, t=t, day=dix, Yrot=Yrot, Ypm=Ypm, used=used, psi=psi, pok=pok, ants=np.array(ANTS),
         **{f"base_{c}": b for c, b in BASE.items()}, dry=DRY, inj=str(INJ))
print(f"prepared: {T} minutes, {len(ud)} observing days, antennas {ANTS}; used channels per ant/pol "
      f"median {int(np.median(used.sum(-1)))} (min {used.sum(-1).min()}, max {used.sum(-1).max()}); p-mode coverage {pok.mean():.3f}"
      f"{'  [DRYRUN]' if DRY else ''}{'  [INJ ' + INJ + ']' if INJ else ''}", flush=True)
