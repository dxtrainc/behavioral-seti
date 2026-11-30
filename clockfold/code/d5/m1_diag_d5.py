#!/usr/bin/env python3
"""[D5 copy (D5_PREREG.txt): Solar Orbiter EUI/FSI; alpha 0.01] [D4 copy (D4_PREREG.txt): clocks from the series file - spacecraft view, light time] Clock folds for Tests 20, 21, 23 (and the Test 24 constant clocks on the same data): prereg/COMMON_20_24.txt with
Amendments 1-2, TEST20/21/23 registrations, MASKED_CANDIDATE_PREREG.txt.
Series from prep_newch.py (raw, flare masks already NaN). Per series (WAVES: versions a = burst-clipped, b = rank /
normal scores per 27-d window; GOES: n):
  GOES: 8-harmonic SOLAR-day fit + constant, fixed 27-d windows (Amendment 2);  a: 5 x robust-sigma clip of the 1-d
  detrended series per 27-d window, cleaning redone;  b: normal scores per 27-d window;
  rotation/constant clocks: 1-d running median removed for tests with period < 1 d, 10-d for >= 1 d;
  p-mode clock (GOLF MEAN phase, bins near GOLF gaps dropped): 0.25-d running mean, 5-sigma clip per 27-d window, redone.
Statistic: phase-binned FFT (M per Amendment 1), power at harmonic k over the mean of local decoys 5 <= |j| <= 60,
p = (1 + r/n)^-n; p-mode as fold_norp_pmode.py (M = 8, padded x4, k = 2..22, k = 1 reported). 40 wrong-rate clocks;
clock-independent line masks (p < 1e-4, +-2/span); GOES: solar- and sidereal-day harmonics notched +-2.5/27 c/d; WAVES:
no notch. Bonferroni at 0.01 over all counted tests; leave-one-out (> 1 of 40 firing -> threshold below the second-lowest
wrong-clock minimum); masked-candidate rule; halves (p < 1e-3 in both) for anything below the threshold.
Injections (registered run only): square wave at Carrington k = 128, eq and eqS at the same period, p-mode k = 4
(constant clocks: see --const), eps 1e-5 .. 1e-1 in half decades, 5 random phases, into the RAW series.
--dry: clock phases get a random offset per UT day (independent per clock); no injections.
Usage: fold_newch.py SER.npz OUT.txt [--dry] [--const] [--nproc N]"""
import os, sys, math, time, warnings
import numpy as np, pandas as pd
from multiprocessing import Pool
from scipy.fft import next_fast_len
from scipy.stats import norm
warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.expanduser("~/radio")); import clocks_true as CT; from carrington import L0_deg
A = sys.argv; SER, OUT = A[1:3]; DRY, CONST = "--dry" in A, "--const" in A
NPROC = int(A[A.index("--nproc") + 1]) if "--nproc" in A else 32
Z = np.load(SER); T = Z["t"].astype(float); R = Z["R"]; NAMES = [str(s) for s in Z["names"]]; KIND = str(Z["kind"])
MINBIT, PMAXD, ALPHA, WIN = float(Z["minbit"]), 3.5, 0.01, 27.0    # D5: alpha 0.01 (single run)
if "pmax" in Z.files: PMAXD = float(Z["pmax"])                                            # Test 4: ground sessions, bits <= 8 h
DAYNOTCH = KIND == "goes" or ("daynotch" in Z.files and bool(Z["daynotch"]))           # COMMON Amendment 4 (Test 20 rerun)
DAILYFIT = KIND == "goes" or ("dailyfit" in Z.files and bool(Z["dailyfit"]))           # Test 2: ground sessions with versions a/b
J = np.concatenate([np.arange(-60, -4), np.arange(5, 61)])
rng0 = np.random.default_rng(11); SC = np.concatenate([[1.0], 1 + rng0.choice([-1, 1], 40) * rng0.uniform(0.015, 0.025, 40)])
DELTAS = SC[1:] - 1.0
import os as _os                                                                     # M1: 1,000 max-T clocks (seed 12)
NMAXT = int(_os.environ.get('M1_NMAXT', '1000')); _r12 = np.random.default_rng(12)
SC_MT = 1 + _r12.choice([-1, 1], NMAXT) * _r12.uniform(0.015, 0.025, NMAXT); SC_ALL = np.concatenate([SC, SC_MT])
NOTCH, SIDDAY = 2.5 / WIN, 0.99727
EPS = [float(f"{x:.0e}") for x in 10 ** np.arange(-5, -0.99, 0.5)]
VERS = [(s, v) for s in range(R.shape[1]) for v in (("a", "b") if KIND == "waves" else ("n",))]
# ---------------------------------------------------------------- clocks
if CONST:
    a_ = 7.2973525693e-3; NUH, RYD, COMPTON = 1420405751.768, 3.2898419602508e15, 299792458 / 2.42631023867e-12
    F0 = {"Ha6": NUH * a_**6, "Ha7": NUH * a_**7, "Ra9": RYD * a_**9, "Ra10": RYD * a_**10, "Ca11": COMPTON * a_**11, "Ca12": COMPTON * a_**12}
    RATE = {c: f * 86400.0 for c, f in F0.items()}                                         # cycles per day
    INJ = [("Ha6", 1), ("Ha7", 35)]                                                          # 77.7 min; 5.07 h
else:
    RATE = dict(CT.RATE); INJ = [(c, CT.k_same(c, 128)) for c in CT.INJ]
def ks_for(c): lo = max(1, math.ceil(1 / (PMAXD * RATE[c]))); hi = math.floor(1 / (MINBIT * RATE[c])); return np.arange(lo, hi + 1)
DT = float(np.median(np.diff(T)))                                                     # sampling interval, days
def p2(x): return 1 << int(math.ceil(math.log2(max(x, 1))))
def M_for(c):                                                                       # Amendments 1 and 3
    return max(p2(4 * ks_for(c)[-1]), 16 if CONST else 16384, p2(2 * (1 / RATE[c]) / DT))
day = np.floor(T).astype(np.int64); rngd = np.random.default_rng(20260930)
def dry_off(): u = rngd.uniform(0, 1, day.max() - day.min() + 1); return u[day - day.min()]
if CONST:
    BASE = {c: T * RATE[c] for c in RATE}
else:
    BASE = {c: Z[f"base_{c}"].astype(float) for c in RATE}                                   # D4: spacecraft-centric phases
    for c in BASE: RATE[c] = (BASE[c][-1] - BASE[c][0]) / (T[-1] - T[0])                     # D4: measured mean rate
if DRY:
    for c in BASE: BASE[c] = BASE[c] + dry_off()
# p-mode clock (GOLF MEAN phase), rotation runs only
PMODE = not CONST
if PMODE:
    GDIR, DTG, BAND = "/home/dxtra/virgo", 20.0, (2.4e-3, 3.9e-3)
    import datetime as dt
    from astropy.io import fits
    GOLF_OFF = (dt.datetime(2010, 1, 1) - dt.datetime(1996, 4, 11)).days
    def golf_full(ch):
        d = fits.open(f"{GDIR}/GOLF_26y_{ch}.fits")[0].data.astype(float); gap = d == 0
        v = np.where(gap, 0.0, d - d[~gap].mean()); n = len(v); nf = next_fast_len(n); f = np.fft.fftfreq(nf, DTG)
        w = np.clip(np.minimum((np.abs(f) - BAND[0]) / 2e-4 + 0.5, (BAND[1] - np.abs(f)) / 2e-4 + 0.5), 0, 1)
        V = np.fft.fft(v, nf) * w; V[f < 0] = 0; V[f > 0] *= 2; a = np.fft.ifft(V)[:n]
        ph = np.unwrap(np.angle(a)) / (2 * math.pi); gapnear = np.convolve(gap.astype(float), np.ones(91), mode="same") > 0
        return np.arange(n) * DTG / 86400.0 - GOLF_OFF, ph, gapnear
    tg, phm, gapm = golf_full("MEAN"); _, _, gap1 = golf_full("PM1"); _, _, gap2 = golf_full("PM2")
    TP = T + Z["dt_pm"]                                                                        # D4: light-time-corrected GOLF time
    inr = (TP > tg[0]) & (TP < tg[-1]); ig = np.clip(np.round((TP - tg[0]) * 86400 / DTG).astype(np.int64), 0, len(tg) - 1)
    PMOK = inr & ~(gapm[ig] | gap1[ig] | gap2[ig]); PH = np.where(PMOK, np.interp(TP, tg, phm), np.nan)
    del phm, gapm, gap1, gap2
    if DRY: PH = PH + dry_off()
    g_ = np.flatnonzero(PMOK); P_MEAN = (T[g_[-1]] - T[g_[0]]) / (PH[g_[-1]] - PH[g_[0]]) if len(g_) > 1 else np.nan   # days
    PMOK &= np.isfinite(PH); KS_PM = list(range(1, 23))
    if PMOK.sum() < 1000:                                                           # no overlap with GOLF (it ends 2022-02-28)
        PMODE = False; P_MEAN = float("nan"); MB_PM = 8
    else:
        MB_PM = max(8, p2(2 * P_MEAN / DT))                                         # Amendment 3
# ---------------------------------------------------------------- cleaning
def didx(t): return pd.to_datetime(t, unit="D", origin="2010-01-01")
def rmed(t, x, W): return pd.Series(x, index=didx(t)).rolling(W, center=True, min_periods=10).median().to_numpy()
def runmean(t, x, W):
    c = np.concatenate([[0], np.cumsum(x)]); lo = np.searchsorted(t, t - W / 2); hi = np.searchsorted(t, t + W / 2, side="right")
    return (c[hi] - c[lo]) / np.maximum(hi - lo, 1)
def windows(t):
    wi = np.floor(t / WIN).astype(np.int64); o = np.argsort(wi, kind="stable"); u, st = np.unique(wi[o], return_index=True)
    return [o[a:b] for a, b in zip(st, list(st[1:]) + [len(o)])]
def daily_fit(t, x):
    y = np.full(len(x), np.nan)
    for w in windows(t):
        if len(w) < 300: continue
        ph = 2 * np.pi * t[w]; Am = np.column_stack([np.ones(len(w))] + [f(h * ph) for h in range(1, 9) for f in (np.cos, np.sin)])
        y[w] = x[w] - Am @ np.linalg.lstsq(Am, x[w], rcond=None)[0]
    return y
def nscore(t, x):
    y = np.empty(len(x))
    for w in windows(t):
        r = np.argsort(np.argsort(x[w], kind="stable"), kind="stable"); y[w] = norm.ppf((r + 0.5) / len(w))
    return y
def madkeep(t, y, k=5.0):
    keep = np.ones(len(y), bool)
    for w in windows(t):
        s = 1.4826 * np.median(np.abs(y[w] - np.median(y[w]))); keep[w] = np.abs(y[w]) <= k * max(s, 1e-12)
    return keep
def pipeline(x, ver, need=("short", "long", "pm")):
    """raw full-length x (NaN = invalid/masked) -> {branch: (indices into T, cleaned y)}"""
    ii = np.flatnonzero(np.isfinite(x)); t, v = T[ii], x[ii].astype(float)
    if DAILYFIT:
        v = daily_fit(t, v); g = np.isfinite(v); ii, t, v = ii[g], t[g], v[g]
    if ver == "b": v = nscore(t, v)
    if ver == "a":
        y1 = v - rmed(t, v, "1D"); g = np.isfinite(y1) & madkeep(t, np.nan_to_num(y1)); ii, t, v = ii[g], t[g], v[g]
    out = {}
    for br, W in (("short", "1D"), ("long", "10D")):
        if br in need:
            y = v - rmed(t, v, W); g = np.isfinite(y); out[br] = (ii[g], y[g])
    if "pm" in need and PMODE:
        g = PMOK[ii]; i2, t2, v2 = ii[g], t[g], v[g]
        if len(i2) > 1000:
            y = v2 - runmean(t2, v2, 0.25); k = madkeep(t2, y); i2, t2, v2 = i2[k], t2[k], v2[k]
            out["pm"] = (i2, v2 - runmean(t2, v2, 0.25))
    return out
# ---------------------------------------------------------------- folds
def spec_tests(y, ph, ks, M):
    ph = ph - ph.min(); Phi = int(math.floor(ph.max())); keep = ph < Phi
    Sb = np.bincount(np.floor(ph[keep] * M).astype(np.int64), weights=y[keep], minlength=Phi * M)
    P = np.abs(np.fft.rfft(Sb))**2 / max(keep.sum(), 1); m = ks * Phi; idx = m[:, None] + J[None, :]
    ok = (idx % Phi != 0) & (idx > 0) & (idx < len(P)); null = np.where(ok, P[np.clip(idx, 0, len(P) - 1)], 0).sum(1) / np.maximum(ok.sum(1), 1)
    n = ok.sum(1); r = P[np.minimum(m, len(P) - 1)] / null; return (1 + r / n) ** (-n.astype(float))
def pm_fold(y, cyc, ks, Mb=None, PAD=4):
    Mb = MB_PM if Mb is None else Mb; ph = cyc - cyc.min(); Phi = int(math.floor(ph.max())); g = ph < Phi
    S = np.bincount(np.floor(ph[g] * Mb).astype(np.int64), weights=y[g], minlength=Phi * Mb)
    nf = next_fast_len(PAD * Phi * Mb); P = np.abs(np.fft.rfft(S, n=nf))**2 / max(g.sum(), 1); step = nf / (Phi * Mb); out, seen = [], set()
    for k in ks:
        if Phi / k < 20: continue
        m = int(round(nf / (Mb * k)))
        if m in seen: continue
        seen.add(m); js = [int(round(u_ * step)) for u_ in list(range(-60, -4)) + list(range(5, 61))]
        js = [j for j in js if 0 < m + j < len(P) and abs(j) <= 0.15 * m]
        if len(js) < 20: continue
        n = len(js); r = P[m] / P[[m + j for j in js]].mean(); out.append((k, (1 + r / n) ** (-n)))
    return out
def sq(x): return np.where(np.sin(x) >= 0, 1.0, -1.0)
def rot_all(br, c, sc_list):
    """fold one cleaned branch on clock c for every scale; tests restricted to the branch's periods"""
    ii, y = br; ks = ks_for(c); per = 1 / (ks * RATE[c]); M = M_for(c)
    return ks, per, M, [spec_tests(y, BASE[c][ii] * sc, ks, M) for sc in sc_list]
def job(q):
    s, ver = VERS[q]; t0 = time.time(); x = R[:, s]; br = pipeline(x, ver); res = {}
    for c in RATE:
        ks = ks_for(c); per = 1 / (ks * RATE[c]); M = M_for(c); ps = np.ones((len(SC_ALL), len(ks)))
        for name, sel in (("short", per < 1.0), ("long", per >= 1.0)):
            if not sel.any() or name not in br: continue
            ii, y = br[name]
            for si, sc in enumerate(SC_ALL): ps[si, sel] = spec_tests(y, BASE[c][ii] * sc, ks[sel], M)
        res[c] = (ks, ps)
    pm = {}
    if "pm" in br:
        ii, y = br["pm"]
        for si, d in enumerate([0.0] + list(DELTAS)): pm[si] = pm_fold(y, PH[ii] * (1 + d), KS_PM)
    span = {b: float(T[v[0][-1]] - T[v[0][0]]) for b, v in br.items()}
    return ("main", q), dict(res=res, pm=pm, span=span, n={b: len(v[0]) for b, v in br.items()}, secs=time.time() - t0)
def inj_job(args):
    q, c, k = args; s, ver = VERS[q]; x = R[:, s]; r2 = np.random.default_rng(1000 + 17 * q + len(c) + k); out = {}
    bname = "pm" if c == "pmode" else ("short" if 1 / (k * RATE[c]) < 1.0 else "long")
    for eps in EPS:
        pl = []
        for _ in range(5):
            phi0 = r2.uniform(0, 2 * np.pi)
            u = sq(2 * np.pi * k * BASE[c] + phi0) if c != "pmode" else sq(2 * np.pi * np.nan_to_num(PH) / k + phi0)
            b2 = pipeline(x + eps * u, ver, need=(bname,)).get(bname)
            if b2 is None: pl.append(1.0); continue
            if c == "pmode":
                rr = [p for kk, p in pm_fold(b2[1], PH[b2[0]], [k]) if kk == k]; pl.append(rr[0] if rr else 1.0)
            else:
                pl.append(float(spec_tests(b2[1], BASE[c][b2[0]], np.array([k]), M_for(c))[0]))
        out[eps] = pl
        if max(pl) < 1e-12: break                                                  # far past any threshold
    return ("inj", q, c, k), out
def task(a): return job(a[1]) if a[0] == "main" else inj_job(a[1:])
def halves(q, c, k):
    s, ver = VERS[q]; out = []
    if c == "pmode":
        ii, y = pipeline(R[:, s], ver, need=("pm",))["pm"]
    else:
        per = 1 / (k * RATE[c]); ii, y = pipeline(R[:, s], ver, need=("short" if per < 1 else "long",))["short" if per < 1 else "long"]
    tm = 0.5 * (T[ii[0]] + T[ii[-1]])
    for h in (T[ii] < tm, T[ii] >= tm):
        if c == "pmode":
            rr = [p for kk, p in pm_fold(y[h], PH[ii[h]], [k]) if kk == k]; out.append(rr[0] if rr else 1.0)
        else:
            out.append(float(spec_tests(y[h], BASE[c][ii[h]], np.array([k]), M_for(c))[0]))
    return out
def notch(f):
    if not DAYNOTCH: return np.zeros(np.shape(f), bool)
    f = np.asarray(f, float); a = np.abs(f - np.round(f)); b = np.abs(f - np.round(f * SIDDAY) / SIDDAY)
    return (np.minimum(a, b) < NOTCH) & (f > 0.5)
if __name__ == "__main__":
    log = open(OUT, "w")
    def say(s): print(s, flush=True); log.write(s + "\n"); log.flush()
    say(f"{os.path.basename(SER)}: {len(T)} samples, {T[0]:.1f}-{T[-1]:.1f} d since 2010; series {len(VERS)} ({KIND}); "
        f"clocks {'CONSTANT' if CONST else 'rotation (true synodic + sidereal) + p-mode'}; dry={DRY}")
    say("  harmonics: " + ", ".join(f"{c} k={ks_for(c)[0]}-{ks_for(c)[-1]} (M={M_for(c)})" for c in RATE)
        + (f"; p-mode: {int(PMOK.sum())} samples in GOLF span, mean period {P_MEAN*1440:.2f} min, {MB_PM} bins/cycle" if PMODE else "; p-mode clock: no data inside GOLF's span (dropped)") + f"; sampling {DT*86400:.0f} s")
    TASKS = [("main", q) for q in range(len(VERS))]
    if False: TASKS += [("inj", q, c, k) for q in range(len(VERS)) for c, k in INJ + ([("pmode", 4)] if PMODE else [])]
    RES, INJR = {}, {}
    with Pool(min(NPROC, len(TASKS))) as p:
        for key, val in p.imap_unordered(task, TASKS):
            if key[0] == "main": RES[key[1]] = val
            else: INJR[key[1:]] = val
    for q in range(len(VERS)):
        s, ver = VERS[q]; say(f"  [{q}] {NAMES[s]} {ver}: n {RES[q]['n']}  {RES[q]['secs']:.0f} s")
    def rot_items(q, si):
        for c, (ks, ps) in RES[q]["res"].items():
            fr = ks * SC_ALL[si] * RATE[c]; yield c, ks, ps[si], fr
    def pm_items(q, si):
        if si > len(DELTAS): return                                     # M1: max-T clocks have no p-mode twin
        d = 0.0 if si == 0 else DELTAS[si - 1]
        for k, p in RES[q]["pm"].get(si, []): yield k, p, (1 + d) / (k * P_MEAN)
    def lines(q, excl):
        Lr, Lrp, Lp, Lpp = [], [], [], []
        for si in range(1, len(SC)):
            if si == excl: continue
            for c, ks, p, fr in rot_items(q, si): s_ = p < 1e-4; Lr += list(fr[s_]); Lrp += list(p[s_])
            for k, p, f in pm_items(q, si):
                if k >= 2 and p < 1e-4: Lp.append(f); Lpp.append(p)
        return np.array(Lr), np.array(Lrp), np.array(Lp), np.array(Lpp)
    def tol(q, br): return 2.0 / max(RES[q]["span"].get(br, 1.0), 1.0)
    def near_any(L, f, tol):
        """True where f lies within tol of any element of L (same result as min|L - f| < tol, by sorted search)"""
        if not len(L): return np.zeros(len(f), bool)
        Ls = np.sort(L); i = np.searchsorted(Ls, f); lo = Ls[np.clip(i - 1, 0, len(Ls) - 1)]; hi = Ls[np.clip(i, 0, len(Ls) - 1)]
        return np.minimum(np.abs(f - lo), np.abs(hi - f)) < tol
    def counted(q, si, L):
        Lr, _, Lp, _ = L; out, masked = [], []
        tr = tol(q, "short")
        for c, ks, p, fr in rot_items(q, si):
            nt = notch(fr); near = near_any(Lr, fr, tr)
            for k, pp, f, a_, b_ in zip(ks, p, fr, nt, near):
                if a_: continue
                (masked if b_ else out).append((q, c, int(k), float(pp), float(f)))
        tp = tol(q, "pm") * 86400 if "pm" in RES[q]["span"] else 0
        for k, pp, f in pm_items(q, si):
            if k < 2 or notch([f])[0]: continue
            b_ = len(Lp) and np.min(np.abs(Lp - f)) < 2.0 / max(RES[q]["span"].get("pm", 1.0), 1.0)
            (masked if b_ else out).append((q, "pmode", int(k), float(pp), float(f)))
        return out, masked
    LALL = {q: lines(q, None) for q in RES}
    kept, maskd = [], []
    for q in RES: a_, b_ = counted(q, 0, LALL[q]); kept += a_; maskd += b_
    thr = ALPHA / len(kept); P = np.array([x[3] for x in kept])
    for q in range(len(VERS)):
        k1 = [p for k, p, f in pm_items(q, 0) if k == 1]
        if k1 and k1[0] < 1e-3: say(f"  p-mode k=1 (reported, not counted) {NAMES[VERS[q][0]]} {VERS[q][1]}: p {k1[0]:.1e}")
    say(f"tests counted {len(kept)} (rotation/constant + p-mode); Bonferroni p < {thr:.2e}; null check p<0.01 {100*np.mean(P<0.01):.2f}%  p<1e-3 {100*np.mean(P<1e-3):.3f}%")
    wmin = []
    for sj in range(1, len(SC)):
        m_ = 1.0
        for q in RES:
            a_, _ = counted(q, sj, lines(q, sj))
            if a_: m_ = min(m_, min(x[3] for x in a_))
        wmin.append(m_)
    wmin = np.sort(wmin); fires = int(np.sum(wmin < thr))
    say(f"leave-one-out: {fires}/40 wrong clocks fire; lowest {', '.join(f'{x:.1e}' for x in wmin[:3])}")
    if fires > 1: thr = min(thr, wmin[1]); say(f"  -> EMPIRICAL threshold {thr:.2e} (registered rule)")
    for q, c, k, pp, f in sorted(kept, key=lambda x: x[3])[:10]:
        s, ver = VERS[q]; say(f"  {pp:.2e}  {NAMES[s]} {ver}  {c:6s} k={k:5d}  period {1440/f:9.2f} min  {'PASSES' if pp < thr else ''}")
    flagged = []
    for q, c, k, pp, f in maskd:
        if pp >= thr: continue
        Lr, Lrp, Lp, Lpp = LALL[q]; LL, LP = (Lp, Lpp) if c == "pmode" else (Lr, Lrp)
        near = np.abs(LL - f) < (2.0 / max(RES[q]["span"].get("pm" if c == "pmode" else "short", 1.0), 1.0))
        if near.any() and pp <= 1e-3 * LP[near].min(): flagged.append((q, c, k, pp, f, LP[near].min()))
    say(f"MASKED (Test 26): {sum(1 for x in maskd if x[3] < thr)} true tests below the threshold removed by line masks; masked candidates: {len(flagged)}")
    cands = [(q, c, k, pp) for q, c, k, pp, f in kept if pp < thr] + [(q, c, k, pp) for q, c, k, pp, f, _ in flagged]
    HV = {}
    for q, c, k, pp in cands[:20]:
        h = HV[(q, c, k)] = halves(q, c, k); s, ver = VERS[q]
        say(f"  CANDIDATE {NAMES[s]} {ver} {c} k={k} p {pp:.1e}: halves {h[0]:.1e} {h[1]:.1e} -> {'BOTH < 1e-3' if max(h) < 1e-3 else 'fails halves'}")
    EMP = wmin[1] if fires > 1 else np.inf; Ps = np.sort(P); NH = 0                  # MULTIPLICITY_PREREG item 1: Holm step-down
    for j_, p_ in enumerate(Ps):
        if p_ <= min(0.01 / (len(Ps) - j_), EMP): NH += 1
        else: break
    say(f"Holm step-down (alpha 0.01{', capped by the empirical threshold' if fires > 1 else ''}): {NH} tests pass; Bonferroni: {int(np.sum(P < thr))}")
    say(f"final threshold {thr:.2e}; tests passing {int(np.sum(P < thr))}; candidates surviving halves: "
        f"{sum(1 for h in HV.values() if max(h) < 1e-3)}")
    # ---- M1 max-T (M1_PREREG.txt): max-T clocks scored on the true clock's counted set (line masks from the registered 40)
    mT = []; ARG = []
    for sj in range(len(SC), len(SC_ALL)):
        m_ = 1.0; best = None; nbelow = 0; allb = []
        for q in RES:
            a_, _ = counted(q, sj, LALL[q])
            for x in a_:
                if x[3] < thr: nbelow += 1; allb.append(x)
                if x[3] < m_: m_ = x[3]; best = x
        mT.append(m_); ARG.append((sj, float(SC_ALL[sj]), best, nbelow, allb))
    mT = np.sort(mT); THR_MT = float(mT[int(round(0.01 * len(mT))) - 1])
    THR_DEC = min(THR_MT, thr) if fires > 1 else THR_MT          # capped by an empirical LOO threshold where one was set
    between = [x for x in kept if THR_DEC > x[3] >= thr]
    FW = float(np.mean(mT < thr)); NB = int(np.sum(mT < thr))
    np.save(OUT.replace(".txt", "_maxT_minp.npy"), mT)
    say(f"M1 MAX-T: {len(mT)} max-T clocks; 1st percentile of their min counted p = {THR_MT:.3e} (lowest {mT[0]:.1e}, median {np.median(mT):.1e}); "
        f"max-T decision threshold {THR_DEC:.3e}; registered final threshold {thr:.3e}; ratio {THR_DEC / thr:.2e}; N_eff = 0.01/thr_maxT = {0.01 / THR_MT:,.0f} vs {len(kept):,} counted tests; "
        f"true-clock tests between the two thresholds: {len(between)}" + ("" if not between else " (POST-HOC FLAGS, not detections: " +
        "; ".join(f"{NAMES[VERS[q][0]]} {VERS[q][1]} {c} k={k} p={pp:.2e}" for q, c, k, pp, f in between[:5]) + ")"))
    say(f"M1 EMPIRICAL FWER of the registered threshold: {NB} of {len(mT)} max-T clocks have a counted test below {thr:.3e} "
        f"({100 * FW:.1f}%; nominal 1%); max-T minima saved to {OUT.replace('.txt', '_maxT_minp.npy')}")
    import json as _json
    def tc_p(q, c, f):                                     # true-clock p at the harmonic nearest f, and whether that test is masked
        for c2, ks, p, fr in rot_items(q, 0):
            if c2 != c: continue
            i = int(np.argmin(np.abs(fr - f))); return int(ks[i]), float(p[i]), float(fr[i])
        return None, None, None
    rows = []
    for sj, sc, b, nb, allb in ARG:
        if b is None: continue
        q, c, k, pp, f = b; k0, p0, f0 = tc_p(q, c, f)
        Lr = LALL[q][0]; dmask = float(np.min(np.abs(Lr - f))) if len(Lr) else float("inf")
        rows.append(dict(sj=sj, sc=sc, series=f"{NAMES[VERS[q][0]]} {VERS[q][1]}", clock=c, k=k, p=pp, f_cpd=f,
                         period_h=24.0 / f, dist_int_cpd=abs(f - round(f)), nearest_40clock_line_cpd=dmask, tol=tol(q, "short"),
                         true_k=k0, true_p=p0, true_f=f0, n_below_thr=nb,
                         below=[(f"{NAMES[VERS[x[0]][0]]} {VERS[x[0]][1]}", x[1], x[2], x[3], x[4]) for x in sorted(allb, key=lambda z: z[3])[:10]]))
    rows.sort(key=lambda r: r["p"])
    _json.dump(rows, open(OUT.replace(".txt", "_diag.json"), "w"), indent=0)
    say("M1 DIAG (post-hoc, not registered): max-T clocks whose minimum beats the registered threshold, by minimum p")
    for r in rows:
        if r["p"] >= thr: break
        say(f"  sc {r['sc']:.5f} {r['series']:<24} {r['clock']:<6} k={r['k']:<5} f={r['f_cpd']:.5f} c/d ({r['period_h']:.3f} h) p={r['p']:.2e} "
            f"|f-int|={r['dist_int_cpd']:.4f} nearest 40-clock line {r['nearest_40clock_line_cpd']:.4f} (tol {r['tol']:.4f}); "
            f"true clock k={r['true_k']} f={r['true_f']:.5f} p={r['true_p']:.1e}; tests below thr {r['n_below_thr']}")
    sys.exit(0)
    if not DRY:
        say("INJECTIONS (5 random phases each; recovered = p < final threshold; smallest eps with 5/5 per series):")
        for c, k in INJ + ([("pmode", 4)] if PMODE else []):
            row = []
            for q in range(len(VERS)):
                best = None
                for eps in EPS:
                    pl = INJR.get((q, c, k), {}).get(eps)
                    if pl is None: continue
                    if sum(p < thr for p in pl) == 5: best = eps; break
                row.append(best)
            vals = [b for b in row if b is not None]
            say(f"  {c} k={k}: per series " + " ".join("-" if b is None else f"{b:.0e}" for b in row)
                + (f"; median {np.median(vals):.0e}, best {min(vals):.0e}" if vals else "; not reached"))
    if not DRY:
        say("M1 INJECTIONS at the max-T threshold (same injection p-values): smallest eps with 5/5 per series")
        for c, k in INJ + ([("pmode", 4)] if PMODE else []):
            row = []
            for q in range(len(VERS)):
                best = None
                for eps in EPS:
                    pl = INJR.get((q, c, k), {}).get(eps)
                    if pl is None: continue
                    if sum(p < THR_DEC for p in pl) == 5: best = eps; break
                row.append(best)
            vals = [b for b in row if b is not None]
            say(f"  {c} k={k}: per series " + " ".join("-" if b is None else f"{b:.0e}" for b in row)
                + (f"; median {np.median(vals):.0e}, best {min(vals):.0e}" if vals else "; not reached"))
    np.savez(OUT.replace(".txt", ".npz"), **{f"rot|{q}|{c}": RES[q]["res"][c][1][0] for q in RES for c in RES[q]["res"]},
             **{f"ks|{c}": ks_for(c) for c in RATE}, names=np.array([f"{NAMES[s]} {v}" for s, v in VERS]))
    say(f"DONE {OUT}")
