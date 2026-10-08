#!/usr/bin/env python3
"""[BLIND ROUND 2 FAMILY copy: + masked-test listing, MASKED_CANDIDATE_PREREG Amendment 1] [ERRATUM RERUN copy, ERRATUM_CLOCKS_PREREG.txt: true-orbit synodic + sidereal clocks, injections on carr/eq/eqS] HARPS-N version (HARPSN_PREREG.txt, 2026-09-28): series = CCF contrast, FWHM, bisector, RV (labels 1-4); La Palma;
bits 20 min - 4 h, M = 16384; injection added to the RAW series before cleaning (square wave at Carrington k = 1000 and 300).
Original description follows.
Rotation-clock search in disc-integrated solar radio flux (ground-based: RSTN, NoRP), 2026-09-26.

Input: a 1-minute file from radio_1min.py (all sites and years joined, one series per frequency).
Cleaning, per site, all LINEAR in the data (so an injected signal is cleaned by the same projection and scaled):
  1. each observing session (one local solar day; sessions never span local midnight) has a quadratic in time removed.
     Ground sites observe ~9-12 h a day and calibration shifts from day to day, so nothing slower than a session
     survives; the search is therefore limited to periods <= RADIO_PMAX_H (default 8 h).
  2. the average daily shape (Fourier series in local solar time, 8 harmonics of 1 c/d, plus a linear trend) is fitted
     and removed in FIXED 27-d windows counted from 2010-01-01. The windows are not tied to any tested clock: fit
     windows aligned to Carrington rotations imprinted every Carrington harmonic on the HMI disc series (2026-09-26).
Clocks: Carrington phase from the ephemeris (carrington.py; matches AIA CRLN_OBS to 0.04 deg rms), time-anchored as in
combine_years.py; equatorial and interior rates as in the SDO searches. Harmonics with 1.28 h <= period <= RADIO_PMAX_H.
Statistic, null, masks and calibration exactly as fold_disc16_orb.py: power at harmonic k over the mean of local
off-harmonic decoys, p = (1 + r/n)^-n; 40 wrong-rate clocks map clock-independent lines (p < 1e-4), masked; harmonics
of the SOLAR day (n c/d) and of the sidereal day (n/0.99727 c/d) are notched (width below) (ground sessions and
the 27-d daily-shape fit); Bonferroni over every counted test of every frequency at alpha = 0.01; leave-one-out
wrong-clock calibration; injection at Carrington k = 128 (5.1 h) into the raw series before cleaning.
OUTLIER CLIP (added 2026-09-26 after the first RSTN run, whose cleaned residual scatter was 15-30% per minute against
2-3% for NoRP): after cleaning, residuals beyond RADIO_CLIP (default 5) x the robust (MAD) spread of their site and 27-d
window are dropped, and the remaining points are cleaned again from scratch, so data and injected signals share one
fit on one point set. The window is the clock-free 27-d one. RADIO_CLIP=0 disables it.
DAY NOTCH WIDTH (amended 2026-09-26, after the first NoRP run failed calibration at 5/40): the notch was +-1.5/27.2753
c/d. The wrong clocks that fired sat 0.068-0.086 c/d below the 11th and 17th solar-day harmonics: the second sideband
(+-2/27 c/d) that refitting the daily shape in 27-d windows leaves around each daily harmonic. The notch is now
+-RADIO_NOTCH_W/27 c/d (default 2.5: both sidebands plus half a bin), applied to every radio series alike.
Every leading test is refolded SITE BY SITE: a solar signal must appear at every site; a site's own systematics do not.
Usage: fold_radio.py RADIO1MIN.npz [NPROC]   env: RADIO_PMAX_H (8), FOLD_EPS (1e-4,3e-4,1e-3,3e-3), RADIO_FREQS (idx list)"""
import os, sys, math, time
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from carrington import L0_deg
SRC = sys.argv[1]; NPROC = int(sys.argv[2]) if len(sys.argv) > 2 else 8
ALPHA, M = 0.01, 16384
J = np.concatenate([np.arange(-60, -4), np.arange(5, 61)])
PMAX = 4.0 / 24.0; PMIN = 20.0 / 1440.0
EPS = [float(e) for e in os.environ.get("FOLD_EPS", "1e-4,3e-4,1e-3,3e-3").split(",")]
import sys as _s, os as _o; _s.path.insert(0, _o.path.expanduser("~/radio")); import clocks_true as CT
RATE = dict(CT.RATE)   # ERRATUM_CLOCKS_PREREG: true-orbit synodic + sidereal clocks
rng = np.random.default_rng(11); SC = np.concatenate([[1.0], 1 + rng.choice([-1, 1], 40) * rng.uniform(0.015, 0.025, 40)])
MINSES, MINWIN = 12, 60                     # Amendment 1: 5-min cadence (the radio values 60 / 300 assumed 1-min data)
SIDDAY = 0.99727; WIN = 27.0; NOTCH = float(os.environ.get("RADIO_NOTCH_W", "2.5")) / WIN; CLIP = float(os.environ.get("RADIO_CLIP", "5"))
LON = {"lapalma": -17.88, "learmonth": 114.08, "palehua": -158.10, "sagamore-hill": -70.82, "san-vito": 17.85, "nobeyama": 138.47}
Z0 = np.load(SRC); FREQS = Z0["freqs"]; SITES = [str(s) for s in Z0["sites"]]
QS = [int(q) for q in os.environ["RADIO_FREQS"].split(",")] if "RADIO_FREQS" in os.environ else [q for q in range(len(FREQS)) if f"t{q}" in Z0.files]

def clean(t, v, s):
    """Linear cleaning (see docstring). Returns residual (nan where a session or window was too short)."""
    out = np.full(len(v), np.nan)
    for si in np.unique(s):
        w = np.flatnonzero(s == si); tt = t[w]; x = v[w].astype(float)
        lt = tt + LON[SITES[si]] / 360.0                                   # local solar time, days
        ses = np.floor(lt).astype(np.int64); u, inv = np.unique(ses, return_inverse=True)
        dx = lt - (u[inv] + 0.5)
        S = lambda a: np.bincount(inv, weights=a, minlength=len(u))
        n, s1, s2, s3, s4 = S(np.ones_like(dx)), S(dx), S(dx**2), S(dx**3), S(dx**4)
        y0, y1, y2 = S(x), S(x * dx), S(x * dx**2)
        A = np.stack([np.stack([n, s1, s2], -1), np.stack([s1, s2, s3], -1), np.stack([s2, s3, s4], -1)], -2)
        ok = n >= MINSES                                                     # >= 1 h of exposures in the session
        A[~ok] = np.eye(3); b = np.stack([y0, y1, y2], -1); b[~ok] = 0
        c = np.linalg.solve(A, b[..., None])[..., 0]
        r = x - (c[inv, 0] + c[inv, 1] * dx + c[inv, 2] * dx**2); r[~ok[inv]] = np.nan
        wi = np.floor(tt / WIN).astype(np.int64); ph = 2 * np.pi * (lt % 1.0)
        for k in np.unique(wi):
            m = (wi == k) & np.isfinite(r)
            if m.sum() < MINWIN: r[wi == k] = np.nan; continue
            cols = [np.ones(m.sum()), tt[m] - tt[m].mean()] + [f(h * ph[m]) for h in range(1, 9) for f in (np.cos, np.sin)]
            A2 = np.column_stack(cols); r[m] -= A2 @ np.linalg.lstsq(A2, r[m], rcond=None)[0]
        out[w] = r
    return out

def cleaned(t, v, s):
    """clean -> drop non-finite -> (clip outliers per site and 27-d window -> clean again). Returns t, v, s, y, info."""
    y = clean(t, v, s); g = np.isfinite(y); t, v, s, y = t[g], v[g], s[g], y[g]; info = {"clipped": 0.0}
    if CLIP > 0:
        grp = s.astype(np.int64) * 100000 + np.floor(t / WIN).astype(np.int64)
        u, inv = np.unique(grp, return_inverse=True); sig = np.zeros(len(u))
        o = np.argsort(inv, kind="stable"); bounds = np.searchsorted(inv[o], np.arange(len(u) + 1))
        for i in range(len(u)):
            r = y[o[bounds[i]:bounds[i + 1]]]; sig[i] = 1.4826 * np.median(np.abs(r - np.median(r)))
        keep = np.abs(y) <= CLIP * np.maximum(sig[inv], 1e-12)
        info = {"clipped": float(1 - keep.mean()), "rms_before": float(np.std(y)), "robust_sigma": float(np.median(sig))}
        t, v, s = t[keep], v[keep], s[keep]
        y = clean(t, v, s); g = np.isfinite(y); t, v, s, y = t[g], v[g], s[g], y[g]
    return t, v, s, y, info

def phases(t):
    L0 = L0_deg(t); frac = (-L0 / 360.0) % 1.0
    phic = frac + np.round(t / 27.2753 - frac)
    return CT.bases(t, phic - phic[0])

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

def job(q):
    t0 = time.time()
    Z = np.load(SRC); t, v, s = Z[f"t{q}"], Z[f"v{q}"].astype(float), Z[f"s{q}"]
    t, v, s, y, info = cleaned(t, v, s)
    B = phases(t); res = {}
    for c in RATE:
        ks = ks_for(c); res[c] = [(ks, spec_tests(y, B[c] * sc, ks), ks * sc * RATE[c]) for sc in SC]
    # injection: cleaning is linear, so clean a unit signal once per trial and scale it
    # injection BEFORE cleaning (queue method rule): square wave on the raw series, then the full cleaning incl. clip
    r2 = np.random.default_rng(3); injp = {}
    EPSq = (1e-4, 3e-4, 1e-3, 3e-3) if q == 0 else (0.03, 0.1, 0.3, 1.0)
    if "HARPS_EPS" in os.environ: EPSq = tuple(float(e) for e in os.environ["HARPS_EPS"].split(","))   # colour test Part C (S-index)
    Z0 = np.load(SRC); traw, vraw, sraw = Z0[f"t{q}"], Z0[f"v{q}"].astype(float), Z0[f"s{q}"]
    Lr = L0_deg(traw); fr_ = (-Lr / 360.0) % 1.0; carr_raw = fr_ + np.round(traw / 27.2753 - fr_)
    Braw = CT.bases(traw, carr_raw)
    for cI in CT.INJ:
        for kin0 in (1000, 300):
            kin = CT.k_same(cI, kin0)
            for eps in EPSq:
                injp[(cI, kin, eps)] = []
                for _ in range(5):
                    g = np.sign(np.sin(2 * np.pi * kin * Braw[cI] + r2.uniform(0, 2 * np.pi)))
                    ti, vi, si_, yi, _ = cleaned(traw, vraw + eps * g, sraw)
                    injp[(cI, kin, eps)].append(spec_tests(yi, phases(ti)[cI], np.array([kin]))[0])
    return q, dict(n=len(t), days=len(np.unique(np.floor(t))), sites=np.bincount(s, minlength=len(SITES)).tolist(),
                   res=res, injp=injp, secs=time.time() - t0, rms=float(np.std(y)), span=float(t[-1] - t[0]), info=info)

def site_check(q, c, k):
    Z = np.load(SRC); t, v, s = Z[f"t{q}"], Z[f"v{q}"].astype(float), Z[f"s{q}"]
    t, v, s, y, _ = cleaned(t, v, s); out = []
    for si in np.unique(s):
        m = s == si
        if m.sum() < 20000: continue
        out.append(f"{SITES[si]} {spec_tests(y[m], phases(t[m])[c], np.array([k]))[0]:.1e}")
    return ", ".join(out)

if __name__ == "__main__":
    print(f"{SRC}: frequencies {[f'{FREQS[q]:.0f}' for q in QS]} MHz; periods {PMIN*24:.2f}-{PMAX*24:.1f} h; "
          f"harmonics carr {ks_for('carr')[[0, -1]]}, eq {ks_for('eq')[[0, -1]]}, core {ks_for('core')[[0, -1]]}", flush=True)
    with Pool(min(NPROC, len(QS))) as p: R = dict(p.map(job, QS))
    for q in QS:
        r = R[q]; print(f"  {FREQS[q]:6.0f} MHz: {r['n']} min on {r['days']} d, per site {r['sites']}, residual rms {r['rms']:.2e}, {r['secs']:.0f} s; clip {r['info']}", flush=True)
    def lines(q, excl):
        return np.array([f for c in RATE for si in range(1, len(SC)) if si != excl for ks, p, fr in [R[q]["res"][c][si]] for f in fr[p < 1e-4]])
    def counted(q, si, L):
        out = []
        for c in RATE:
            ks, p, fr = R[q]["res"][c][si]
            bad = daynotch(fr) | ((np.min(np.abs(L[:, None] - fr[None, :]), 0) < 2.0 / R[q]['span']) if len(L) else False)
            out += [(q, c, int(k), float(pp), float(f)) for k, pp, f, b in zip(ks, p, fr, bad) if not b]
        return out
    Lall = {q: lines(q, None) for q in QS}
    kept = [x for q in QS for x in counted(q, 0, Lall[q])]
    thr = ALPHA / len(kept); P = np.array([x[3] for x in kept])
    print(f"tests counted {len(kept)} (after solar/sidereal-day notches and wrong-clock lines); Bonferroni p < {thr:.2e}")
    print(f"null check: p<0.01 {100*np.mean(P<0.01):.2f}%  p<1e-3 {100*np.mean(P<1e-3):.3f}%")
    top = sorted(kept, key=lambda x: x[3])[:8]
    for q, c, k, pp, f in top:
        print(f"  {FREQS[q]:6.0f} MHz  {c:4s} k={k:3d}  period {24/f:6.2f} h  p {pp:.2e}  {'DETECTION' if pp < thr else ''}", flush=True)
    for q, c, k, pp, f in top[:3]:
        print(f"    by site, {FREQS[q]:.0f} MHz {c} k={k}: {site_check(q, c, k)}", flush=True)
    fires, wmin = 0, []
    for sj in range(1, len(SC)):
        mp = min([x[3] for q in QS for x in counted(q, sj, lines(q, sj))] + [1.0]); wmin.append(mp); fires += mp < thr
    print(f"leave-one-out calibration: {fires}/40 wrong clocks fire; wrong-clock minima (lowest 3): {', '.join(f'{x:.1e}' for x in sorted(wmin)[:3])}")
    # ---- MASKED_CANDIDATE_PREREG.txt (Test 26): true-clock tests removed by the wrong-clock line mask
    thr_use = min(thr, sorted(wmin)[1]) if fires > 1 else thr
    nmask = 0; flagged = []
    for q in QS:
        tol = 2.0 / R[q]["span"]; LF, LPv = [], []
        for c in RATE:
            for si in range(1, len(SC)):
                ks, pp, fr = R[q]["res"][c][si]; sel = pp < 1e-4; LF += list(fr[sel]); LPv += list(pp[sel])
        LF, LPv = np.array(LF), np.array(LPv)
        if not len(LF): continue
        for c in RATE:
            ks, p, fr = R[q]["res"][c][0]
            for k, pp, f in zip(ks, p, fr):
                if pp >= thr_use or daynotch(np.array([f]))[0]: continue
                near = np.abs(LF - f) < tol
                if not near.any(): continue
                nmask += 1; lmin = LPv[near].min()
                Pk = dict(zip([int(x) for x in ks], [float(x) for x in p]))
                odd = [(m, Pk[m * int(k)]) for m in (3, 5, 7) if m * int(k) in Pk and not daynotch(np.array([m * f]))[0]]
                fam = any(x < 1e-4 for _, x in odd)
                print("  MASKED TEST %s %s k=%d (%.3f h) p %.1e, masking line %.1e; odd: %s%s" % (FREQS[q], c, int(k), 24 / f, pp, lmin, ", ".join("%dk %.1e" % (m, x) for m, x in odd) or "none in range", "  -> FAMILY CANDIDATE" if fam else ""), flush=True)
                if pp <= 1e-3 * lmin: flagged.append((q, c, int(k), float(pp), float(f), float(lmin)))
    print(f"MASKED (Test 26): {nmask} true tests below the threshold ({thr_use:.1e}) were removed by the line mask; "
          f"masked candidates (>= 1e3 stronger than the masking line): {len(flagged)}", flush=True)
    for q, c, k, pp, f, lmin in sorted(flagged, key=lambda x: x[3])[:10]:
        print(f"  MASKED CANDIDATE {FREQS[q]:6.0f} {c:5s} k={k:4d} period {24/f:6.2f} h  p {pp:.1e}  (masking wrong-clock line p {lmin:.1e})", flush=True)
    NAMES = {0: "contrast", 1: "FWHM", 2: "bisector", 3: "RV"}
    if "HARPS_NAMES" in os.environ: NAMES = dict(enumerate(os.environ["HARPS_NAMES"].split(",")))
    for q in QS:
        for (cI, kin, eps), pl in R[q]["injp"].items():
            print(f"  injection {NAMES[q]:8s} {cI:4s} k={kin} ({1440/(kin*RATE[cI]):.0f} min) amplitude {eps:g}: recovered {sum(pp < thr for pp in pl)}/5")
