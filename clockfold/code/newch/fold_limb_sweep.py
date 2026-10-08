#!/usr/bin/env python3
"""[SENSITIVITY SWEEP copy (fold_limb), SENS_CURVES_PREREG.txt + SENS_CURVES_IMPL2.txt] Test 22: limb darkening from the AIA 1700 A cells (prereg/TEST22_LIMB_PREREG.txt + Amendment 1; COMMON_20_24.txt).
Per frame (Amendment 2), weighted fits over the 60-bin radial profile P(r), bins with mu > 0.3 (weight: pixel count):  ln I = a + b ln(mu)  (b,
primary) and  ln I = a' + c (1 - mu)  (c, check); frames with < 50 valid bins dropped. Both series folded as the 16-yr disc
search after the erratum (fold_disc16_orb_aud.py): SDO orbital fit (0.99727 d, 8 harmonics + linear trend, fixed 27-d
windows), 10-d / 1-d running-mean detrends, harmonics k = 8..512 of six rotation clocks (periods < 3.5 d), local decoys,
p = (1 + r/n)^-n, 40 wrong clocks, orbital notch, one Bonferroni over both series, leave-one-out, masked-candidate rule,
halves for anything below the threshold. Injection: square wave, 5 phases, eps x mean|b| into b and eps |b| beta(t) into c.
Usage: fold_limb.py OUT.txt [--dry]"""
import os, sys, math, numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.expanduser("~/radio")); import clocks_true as CT
OUT = sys.argv[1]; DRY = "--dry" in sys.argv
CACHE = os.path.expanduser("~/newch/limb_series_prof.npz")      # Amendment 2: per-frame radial profiles (aia_profile.py)
if not os.path.exists(CACHE):
    import glob
    r = (np.arange(60) + 0.5) / 60; MU = np.sqrt(1 - r**2); SEL = MU > 0.3; LM, OM = np.log(MU[SEL]), (1 - MU[SEL])
    T_, CR, B_, C_, BE, NV = [], [], [], [], [], []
    for f in sorted(glob.glob(os.path.expanduser("~/newch/aiaprof/*/*.npz"))):
        z = np.load(f)
        if len(z["tobs"]) == 0: continue
        P = z["prof"][:, SEL].astype(float); w = z["cnt"][:, SEL].astype(float); ok = np.isfinite(P) & (P > 0) & (w > 0); w = np.where(ok, w, 0.0)
        y = np.where(ok, np.log(np.where(ok, P, 1.0)), 0.0)
        def slope(x, yy):
            Sw, Sx, Sy = w.sum(1), (w * x).sum(1), (w * yy).sum(1); Sxx, Sxy = (w * x * x).sum(1), (w * x * yy).sum(1)
            return (Sw * Sxy - Sx * Sy) / (Sw * Sxx - Sx**2)
        T_.append(z["tobs"]); CR.append(z["crln"]); B_.append(slope(LM[None, :] + 0 * y, y)); C_.append(slope(OM[None, :] + 0 * y, y))
        BE.append(slope(OM[None, :] + 0 * y, LM[None, :] + 0 * y)); NV.append(ok.sum(1))
    tobs = np.concatenate(T_); crln = np.concatenate(CR); o = np.argsort(tobs)
    frac = (-crln[o] / 360.0) % 1.0; phic = frac + np.round(tobs[o] / 27.2753 - frac)
    np.savez(CACHE, tobs=tobs[o], phic=phic, b=np.concatenate(B_)[o], c=np.concatenate(C_)[o], beta=np.concatenate(BE)[o], nv=np.concatenate(NV)[o])
# frames need >= 50 of the 57 profile bins with mu > 0.3 (the profile analogue of >= 100 cells)
L = np.load(CACHE); g = (L["nv"] >= 50) & np.isfinite(L["b"]) & np.isfinite(L["c"]) & np.isfinite(L["beta"])
t = L["tobs"][g]; phic = L["phic"][g] - L["phic"][g][0]; SER = {"b": L["b"][g], "c": L["c"][g]}; BETA = L["beta"][g]
BBAR = float(np.mean(np.abs(SER["b"])))
SIDDAY = 0.99727; WIN = np.floor((t - t[0]) / 27.0 + 0.37).astype(int)
RATE = dict(CT.RATE); BASE = CT.bases(t, phic)
if DRY:
    d_ = np.floor(t).astype(int); u = np.random.default_rng(20260930).uniform(0, 1, (len(RATE), d_.max() - d_.min() + 1))
    BASE = {c: BASE[c] + u[i][d_ - d_.min()] for i, c in enumerate(RATE)}
KS = np.arange(8, 513); M = 2048; J = np.concatenate([np.arange(-60, -4), np.arange(5, 61)])
rng = np.random.default_rng(11); SC = np.concatenate([[1.0], 1 + rng.choice([-1, 1], 40) * rng.uniform(0.015, 0.025, 40)])
TOL = 2.0 / (t[-1] - t[0]); NOTCH = 1.5 / 27.2753
EPS = [float(f"{x:.0e}") for x in 10 ** np.arange(-5, -0.99, 0.5)]
def orbfit(x, tt=None, win=None):
    tt = t if tt is None else tt; win = WIN if win is None else win; out = x.copy(); po = 2 * np.pi * tt / SIDDAY
    for w in np.unique(win):
        s_ = win == w
        if s_.sum() < 200: out[s_] = np.nan; continue
        A = np.column_stack([np.ones(s_.sum()), tt[s_] - tt[s_].mean()] + [f(n * po[s_]) for n in range(1, 9) for f in (np.cos, np.sin)])
        out[s_] = x[s_] - A @ np.linalg.lstsq(A, x[s_], rcond=None)[0]
    return out
def runmean(tt, x, W):
    c = np.concatenate([[0], np.cumsum(x)]); lo = np.searchsorted(tt, tt - W / 2); hi = np.searchsorted(tt, tt + W / 2, side="right")
    return (c[hi] - c[lo]) / np.maximum(hi - lo, 1)
def clean(x, sel=None):
    """orbital fit + 1-d / 10-d detrends; Amendment 3: 5 x MAD clip per fixed 27-d window on the 1-d residual, then the fit
    and detrends are redone on the kept frames. Returns full-length arrays (0 where dropped) and the kept mask."""
    tt = t if sel is None else t[sel]; ww = WIN if sel is None else WIN[sel]
    xr = orbfit(x, tt, ww); ok = np.isfinite(xr); y1 = np.zeros(len(x)); y1[ok] = xr[ok] - runmean(tt[ok], xr[ok], 1.0)
    w27 = np.floor(tt / 27.0).astype(np.int64)
    for k in np.unique(w27[ok]):
        s_ = ok & (w27 == k); r_ = y1[s_]; sg = 1.4826 * np.median(np.abs(r_ - np.median(r_))); ok[s_] = np.abs(r_) <= 5 * max(sg, 1e-12)
    xr2 = np.full(len(x), np.nan); xr2[ok] = orbfit(x[ok], tt[ok], ww[ok]); ok &= np.isfinite(xr2)
    Y = {}
    for W in (10.0, 1.0):
        y = np.zeros(len(x)); y[ok] = xr2[ok] - runmean(tt[ok], xr2[ok], W); Y[W] = y
    return Y, ok
def tests(Y, ok, c, s, only=None, sel=None):
    out = []; base = BASE[c] if sel is None else BASE[c][sel]
    for W, fsel in ((10.0, KS * RATE[c] < 1.0), (1.0, KS * RATE[c] >= 1.0)):
        ks = KS[fsel] if only is None else (np.array([only]) if (only * RATE[c] < 1.0) == (W == 10.0) else np.array([], int))
        if not len(ks): continue
        ph = base[ok] * s; ph = ph - ph.min(); Phi = int(math.floor(ph.max())); keep = ph < Phi
        S = np.bincount(np.floor(ph[keep] * M).astype(np.int64), weights=Y[W][ok][keep], minlength=Phi * M)
        P = np.abs(np.fft.rfft(S))**2 / keep.sum(); m = ks * Phi; idx = m[:, None] + J[None, :]
        okd = (idx % Phi != 0) & (idx > 0) & (idx < len(P)); null = np.where(okd, P[np.clip(idx, 0, len(P) - 1)], 0).sum(1) / okd.sum(1)
        n = okd.sum(1); r = P[m] / null; out += list(zip(ks, (1 + r / n) ** (-n.astype(float)), ks * s * RATE[c]))
    return out
def orbital(f): n = round(f * SIDDAY); return n >= 1 and abs(f - n / SIDDAY) < max(TOL, NOTCH)
def fold_job(nm):
    Y, ok = clean(SER[nm]); return nm, {c: [tests(Y, ok, c, s) for s in SC] for c in RATE}
def sq(x): return np.where(np.sin(x) >= 0, 1.0, -1.0)
def inj_job(a):
    nm, kI = a; cI = "carr"; r2 = np.random.default_rng(7 + len(nm) * 31 + kI); out = {}
    for eps in EPS:
        pl = []
        for _ in range(5):
            u = sq(2 * math.pi * kI * BASE[cI] + r2.uniform(0, 2 * math.pi)) * eps * BBAR
            Y, ok = clean(SER[nm] + (u if nm == "b" else u * BETA)); pl.append(tests(Y, ok, cI, 1.0, only=kI)[0][1])
        out[eps] = pl
        if max(pl) < 1e-12: break
    return (nm, kI), out
def run_job(j): return fold_job(j[1]) if j[0] == "fold" else inj_job(j[1:])
if __name__ == "__main__":
    log = open(OUT, "w")
    def say(s): print(s, flush=True); log.write(s + "\n"); log.flush()
    say(f"Test 22 limb darkening: {len(t)} frames ({g.mean():.3f} of all) 2010-2025; mean b {np.mean(SER['b']):.4f} (|b| {BBAR:.4f}), "
        f"mean c {np.mean(SER['c']):.4f}; rms b {np.std(SER['b']):.2e}, c {np.std(SER['c']):.2e}; dry={DRY}")
    jobs = [("fold", nm) for nm in SER] + ([] if DRY else [("inj", nm, int(kk)) for nm in SER for kk in os.environ["SWEEP_K"].split(",")])
    ALL, INJ = {}, {}
    with Pool(len(jobs)) as p:
        for key, val in p.imap_unordered(run_job, jobs):
            if isinstance(key, tuple): INJ[key] = val
            else: ALL[key] = val
    def lines(nm, excl):
        return [(f, p) for c in RATE for si in range(1, len(SC)) if si != excl for k, p, f in ALL[nm][c][si] if p < 1e-4]
    def counted(nm, si, excl):
        L = np.array([f for f, p in lines(nm, excl)]); out, msk = [], []
        for c in RATE:
            for k, p, f in ALL[nm][c][si]:
                if orbital(f): continue
                (msk if (len(L) and np.min(np.abs(L - f)) < TOL) else out).append((nm, c, int(k), float(p), float(f)))
        return out, msk
    kept, maskd = [], []
    for nm in SER: a_, b_ = counted(nm, 0, None); kept += a_; maskd += b_
    thr = 0.01 / len(kept); P = np.array([x[3] for x in kept])
    say(f"tests counted {len(kept)} (b and c); Bonferroni p < {thr:.2e}; null check p<0.01 {100*np.mean(P<0.01):.2f}%  p<1e-3 {100*np.mean(P<1e-3):.3f}%")
    wmin = np.sort([min([x[3] for nm in SER for x in counted(nm, sj, sj)[0]] + [1.0]) for sj in range(1, len(SC))])
    fires = int(np.sum(wmin < thr)); say(f"leave-one-out: {fires}/40 wrong clocks fire; lowest {', '.join(f'{x:.1e}' for x in wmin[:3])}")
    if fires > 1: thr = min(thr, wmin[1]); say(f"  -> EMPIRICAL threshold {thr:.2e} (registered rule)")
    for nm, c, k, p, f in sorted(kept, key=lambda x: x[3])[:10]:
        say(f"  {p:.2e}  {nm}  {c:6s} k={k:3d}  period {24/f:6.2f} h  {'PASSES' if p < thr else ''}")
    flagged = []
    for nm, c, k, p, f in maskd:
        if p >= thr: continue
        LP = [(ff, pp) for ff, pp in lines(nm, None) if abs(ff - f) < TOL]
        if LP and p <= 1e-3 * min(pp for ff, pp in LP): flagged.append((nm, c, k, p, f))
    say(f"MASKED (Test 26): {sum(1 for x in maskd if x[3] < thr)} true tests below the threshold removed by line masks; masked candidates: {len(flagged)}")
    cands = [x for x in kept if x[3] < thr] + flagged; nsurv = 0
    for nm, c, k, p, f in cands[:20]:
        tm = 0.5 * (t[0] + t[-1]); hv = []
        for sel in (t < tm, t >= tm):
            Y, ok = clean(SER[nm][sel], sel); hv.append(tests(Y, ok, c, 1.0, only=k, sel=sel)[0][1])
        nsurv += max(hv) < 1e-3; say(f"  CANDIDATE {nm} {c} k={k} p {p:.1e}: halves {hv[0]:.1e} {hv[1]:.1e}")
    EMP = wmin[1] if fires > 1 else np.inf; Ps = np.sort(P); NH = 0                  # MULTIPLICITY_PREREG item 1: Holm step-down
    for j_, p_ in enumerate(Ps):
        if p_ <= min(0.01 / (len(Ps) - j_), EMP): NH += 1
        else: break
    say(f"Holm step-down (alpha 0.01{', capped by the empirical threshold' if fires > 1 else ''}): {NH} tests pass; Bonferroni: {int(np.sum(P < thr))}")
    say(f"final threshold {thr:.2e}; tests passing {int(np.sum(P < thr))}; candidates surviving halves {nsurv}")
    if not DRY:
        say("INJECTIONS (square wave, 5 phases; eps as a fraction of mean |b|; smallest eps with 5/5 below the final threshold):")
        for (nm, kI), d in sorted(INJ.items()):
            best = next((e for e in EPS if e in d and sum(pp < thr for pp in d[e]) == 5), None)
            say(f"  SWEEP {nm} carr k={kI} ({24 / (kI * RATE['carr']):.2f} h): " + ("not reached" if best is None else f"{best:.0e} of |b| = {best*BBAR:.1e} in b"))
    say(f"DONE {OUT}")
