"""D8 fold library (D8_PREREG.txt FOLDS). Rotation clocks, cleaning, statistic, notch: VERBATIM from ~/radio/fold_harps_aud.py
(HARPSN_PREREG + Amendments 1-2; ERRATUM six clocks). p-mode clock and statistic: VERBATIM pm_fold / golf_full from
~/newch/fold_newch.py. Site La Palma only. DRY: every clock (and the p-mode phase) gets its own random offset per observing
day (local solar day at La Palma), as Test 12."""
import os, sys, math, datetime as dt, numpy as np
from scipy.fft import next_fast_len
sys.path.insert(0, os.path.expanduser("~/radio")); sys.path.insert(0, os.path.expanduser("~/d8"))
import clocks_true as CT
from carrington import L0_deg
ALPHA, M = 0.01, 16384
J = np.concatenate([np.arange(-60, -4), np.arange(5, 61)])
PMAX = 4.0 / 24.0; PMIN = 20.0 / 1440.0
RATE = dict(CT.RATE)
rng = np.random.default_rng(11); SC = np.concatenate([[1.0], 1 + rng.choice([-1, 1], 40) * rng.uniform(0.015, 0.025, 40)])
DELTAS = SC[1:] - 1.0
MINSES, MINWIN = 12, 60
SIDDAY = 0.99727; WIN = 27.0; NOTCH = 2.5 / WIN; CLIP = 5.0
LON = -17.88
DAY0, NDAYS = 10000, 30000                     # dry-run day index = day since 2010 + DAY0 (fixed for every series)
# ---------------- verbatim (single site) from fold_harps_aud.py
def clean(t, v):
    out = np.full(len(v), np.nan); tt = t; x = v.astype(float)
    lt = tt + LON / 360.0
    ses = np.floor(lt).astype(np.int64); u, inv = np.unique(ses, return_inverse=True)
    dx = lt - (u[inv] + 0.5)
    S = lambda a: np.bincount(inv, weights=a, minlength=len(u))
    n, s1, s2, s3, s4 = S(np.ones_like(dx)), S(dx), S(dx**2), S(dx**3), S(dx**4)
    y0, y1, y2 = S(x), S(x * dx), S(x * dx**2)
    A = np.stack([np.stack([n, s1, s2], -1), np.stack([s1, s2, s3], -1), np.stack([s2, s3, s4], -1)], -2)
    ok = n >= MINSES
    A[~ok] = np.eye(3); b = np.stack([y0, y1, y2], -1); b[~ok] = 0
    c = np.linalg.solve(A, b[..., None])[..., 0]
    r = x - (c[inv, 0] + c[inv, 1] * dx + c[inv, 2] * dx**2); r[~ok[inv]] = np.nan
    wi = np.floor(tt / WIN).astype(np.int64); ph = 2 * np.pi * (lt % 1.0)
    for k in np.unique(wi):
        m = (wi == k) & np.isfinite(r)
        if m.sum() < MINWIN: r[wi == k] = np.nan; continue
        cols = [np.ones(m.sum()), tt[m] - tt[m].mean()] + [f(h * ph[m]) for h in range(1, 9) for f in (np.cos, np.sin)]
        A2 = np.column_stack(cols); r[m] -= A2 @ np.linalg.lstsq(A2, r[m], rcond=None)[0]
    return r
def cleaned(t, v):
    y = clean(t, v); g = np.isfinite(y); t, v, y = t[g], v[g], y[g]
    grp = np.floor(t / WIN).astype(np.int64); u, inv = np.unique(grp, return_inverse=True); sig = np.zeros(len(u))
    o = np.argsort(inv, kind="stable"); bounds = np.searchsorted(inv[o], np.arange(len(u) + 1))
    for i in range(len(u)):
        r = y[o[bounds[i]:bounds[i + 1]]]; sig[i] = 1.4826 * np.median(np.abs(r - np.median(r)))
    keep = np.abs(y) <= CLIP * np.maximum(sig[inv], 1e-12); t, v = t[keep], v[keep]
    y = clean(t, v); g = np.isfinite(y); return t[g], y[g]
def ks_for(c): k = np.arange(8, 3001); P = 1 / (k * RATE[c]); return k[(P >= PMIN) & (P <= PMAX)]
def spec_tests(y, ph, ks):
    ph = ph - ph.min(); Phi = int(math.floor(ph.max())); keep = ph < Phi
    Sb = np.bincount(np.floor(ph[keep] * M).astype(np.int64), weights=y[keep], minlength=Phi * M)
    P = np.abs(np.fft.rfft(Sb))**2 / keep.sum(); m = ks * Phi; idx = m[:, None] + J[None, :]
    ok = (idx % Phi != 0) & (idx > 0) & (idx < len(P)); null = np.where(ok, P[np.clip(idx, 0, len(P) - 1)], 0).sum(1) / ok.sum(1)
    n = ok.sum(1); r = P[m] / null; return (1 + r / n) ** (-n.astype(float))
def daynotch(f):
    a = np.abs(f - np.round(f)); b = np.abs(f - np.round(f * SIDDAY) / SIDDAY)
    return (np.minimum(a, b) < NOTCH) & (f > 0.5)
# ---------------- clocks (fold_harps_aud phases) + DRY offsets
def phases(t, dry=False):
    L0 = L0_deg(t); frac = (-L0 / 360.0) % 1.0; phic = frac + np.round(t / 27.2753 - frac); B = CT.bases(t, phic - phic[0])
    if dry:
        day = np.floor(t + LON / 360.0).astype(np.int64) + DAY0                       # fixed epoch: the same day gets the same offset in every series
        for i, c in enumerate(sorted(B)):
            u = np.random.default_rng(20261009 + i).uniform(0, 1, NDAYS); B[c] = B[c] + u[day]
    return B
# ---------------- p-mode (verbatim from fold_newch.py)
GDIR, DTG, BAND = os.path.expanduser("~/virgo"), 20.0, (2.4e-3, 3.9e-3)
def golf_full(ch):
    from astropy.io import fits
    GOLF_OFF = (dt.datetime(2010, 1, 1) - dt.datetime(1996, 4, 11)).days
    d = fits.open(f"{GDIR}/GOLF_26y_{ch}.fits")[0].data.astype(float); gap = d == 0
    v = np.where(gap, 0.0, d - d[~gap].mean()); n = len(v); nf = next_fast_len(n); f = np.fft.fftfreq(nf, DTG)
    w = np.clip(np.minimum((np.abs(f) - BAND[0]) / 2e-4 + 0.5, (BAND[1] - np.abs(f)) / 2e-4 + 0.5), 0, 1)
    V = np.fft.fft(v, nf) * w; V[f < 0] = 0; V[f > 0] *= 2; a = np.fft.ifft(V)[:n]
    ph = np.unwrap(np.angle(a)) / (2 * math.pi); gapnear = np.convolve(gap.astype(float), np.ones(91), mode="same") > 0
    return np.arange(n) * DTG / 86400.0 - GOLF_OFF, ph, gapnear
def golf_phase(t, dry=False):
    tg, phm, gm = golf_full("MEAN"); _, _, g1 = golf_full("PM1"); _, _, g2 = golf_full("PM2")
    inr = (t > tg[0]) & (t < tg[-1]); ig = np.clip(np.round((t - tg[0]) * 86400 / DTG).astype(np.int64), 0, len(tg) - 1)
    ok = inr & ~(gm[ig] | g1[ig] | g2[ig]); PH = np.where(ok, np.interp(t, tg, phm), np.nan)
    if dry:
        day = np.floor(t + LON / 360.0).astype(np.int64) + DAY0; u = np.random.default_rng(20261099).uniform(0, 1, NDAYS)
        PH = PH + u[day]
    return PH
KS_PM = list(range(1, 23)); MB_PM = 8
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
# ---------------- GOLF cached once per process (computed in the parent before the worker pool forks)
_G = {}
def golf_init():
    tg, phm, gm = golf_full("MEAN"); _, _, g1 = golf_full("PM1"); _, _, g2 = golf_full("PM2"); _G.update(tg=tg, phm=phm, gap=gm | g1 | g2)
def golf_phase_cached(t, dry=False):
    tg, phm, gap = _G["tg"], _G["phm"], _G["gap"]
    inr = (t > tg[0]) & (t < tg[-1]); ig = np.clip(np.round((t - tg[0]) * 86400 / DTG).astype(np.int64), 0, len(tg) - 1)
    ok = inr & ~gap[ig]; PH = np.where(ok, np.interp(t, tg, phm), np.nan)
    if dry:
        day = np.floor(t + LON / 360.0).astype(np.int64) + DAY0; u = np.random.default_rng(20261099).uniform(0, 1, NDAYS)
        PH = PH + u[day]
    return PH
