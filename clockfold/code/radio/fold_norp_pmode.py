#!/usr/bin/env python3
"""Fast radio search on the p-mode clock (2026-09-26): Nobeyama Radio Polarimeter flux (1, 2, 3.75, 9.4 GHz) folded on
the MEASURED phase of the solar five-minute oscillation, taken from SOHO/GOLF (disc-integrated Doppler velocity, 20 s,
1996-04-11 to 2022), exactly as the AIA p-mode searches (fold_pmode_multi_fast.py).

Data: red/norp_YYYY.npz 1-s log flux with excursion flags, 1996-2022, averaged to 10-s bins (>= 5 unflagged seconds).
Clock: GOLF MEAN channel band-passed to 2.4-3.9 mHz; instantaneous phase of the analytic signal, computed ONCE over the
whole record (not per chunk), interpolated to the bin times. Bins within 15 min of a GOLF gap in any channel are
dropped. Clock noise from PM1 - PM2.
Cleaning: running-mean detrend over 0.25 d (as the AIA p-mode search for bits <= 22 cycles); then residuals beyond
5x the robust spread of their 27-d window are dropped and the detrend is redone on the rest (as fold_radio.py).
Search: bits k = 2..22 p-mode cycles (~10 min to ~1.9 h: a NoRP session is ~9 h). k = 1 (the oscillation itself) is
reported for information and never counted; radio flux is not required to carry the p-modes.
Statistic, masks and calibration as fold_pmode_multi_fast.py: phase-binned FFT (M = 8 per cycle, padded x4), local
off-harmonic decoys, p = (1 + r/n)^-n; 40 wrong clocks (phase x (1 +- 1.5-2.5%)) map clock-independent lines
(p < 1e-4), masked; the solar- and sidereal-day notch of fold_radio.py (+-2.5/27 c/d) at each test's nominal
frequency; leave-one-out calibration; Bonferroni at 0.01 over all counted tests of the 4 frequencies.
Injection: a sinusoid at k = 4 (one cycle per 4 p-mode cycles, ~21 min) added to the series before cleaning.
Usage: fold_norp_pmode.py RED_DIR [NPROC]"""
import os, sys, math, glob, datetime as dt
import numpy as np
from astropy.io import fits
from scipy.fft import next_fast_len
from multiprocessing import Pool
RD = sys.argv[1]; NPROC = int(sys.argv[2]) if len(sys.argv) > 2 else 8
ALPHA, BAND, M, PAD, DTG = 0.01, (2.4e-3, 3.9e-3), 8, 4, 20.0
GOLF_OFF = (dt.datetime(2010, 1, 1) - dt.datetime(1996, 4, 11)).days            # GOLF sample 0 in days-since-2010
GDIR = "/home/dxtra/virgo"; KS = list(range(1, 23)); NW = 40; LINE_P = 1e-4
EPS = [float(e) for e in os.environ.get("FOLD_EPS", "3e-4,1e-3,3e-3").split(",")]
rng = np.random.default_rng(11); DELTAS = rng.choice([-1, 1], NW) * rng.uniform(0.015, 0.025, NW)
NOTCH_HZ = 2.5 / 27.0 / 86400.0; DAY, SIDD = 86400.0, 86164.1
NB = 8640                                                                          # 10-s bins per day

def golf_full(ch):
    d = fits.open(f"{GDIR}/GOLF_26y_{ch}.fits")[0].data.astype(float); gap = d == 0
    v = np.where(gap, 0.0, d - d[~gap].mean()); n = len(v); nf = next_fast_len(n)
    f = np.fft.fftfreq(nf, DTG)
    w = np.clip(np.minimum((np.abs(f) - BAND[0]) / 2e-4 + 0.5, (BAND[1] - np.abs(f)) / 2e-4 + 0.5), 0, 1)
    V = np.fft.fft(v, nf) * w; V[f < 0] = 0; V[f > 0] *= 2
    a = np.fft.ifft(V)[:n]; ph = np.unwrap(np.angle(a)) / (2 * math.pi)
    gapnear = np.convolve(gap.astype(float), np.ones(91), mode="same") > 0
    tg = np.arange(n) * DTG / 86400.0 - GOLF_OFF                                  # days since 2010-01-01
    return tg, ph, gapnear

def load_norp():
    T, L = [], []
    for f in sorted(glob.glob(os.path.join(RD, "norp_*.npz"))):
        y = int(f[-8:-4])
        if y < 1996 or y > 2022: continue
        z = np.load(f); t = z["t"]; x = np.where(z["flag"], np.nan, z[os.environ.get("NORP_KEY", "logI")]).astype(float)
        b = np.floor(t * NB).astype(np.int64); u, inv = np.unique(b, return_inverse=True)
        row = np.empty((len(u), 4))
        for q in range(4):
            g = np.isfinite(x[:, q]); c = np.bincount(inv[g], minlength=len(u)); s = np.bincount(inv[g], weights=x[g, q], minlength=len(u))
            row[:, q] = np.where(c >= 5, s / np.maximum(c, 1), np.nan)
        T.append((u + 0.5) / NB); L.append(row); print(f"  {os.path.basename(f)}: {len(u)} 10-s bins", flush=True)
    return np.concatenate(T), np.concatenate(L)

def runmean(tt, x, W):
    c = np.concatenate([[0], np.cumsum(x)]); lo = np.searchsorted(tt, tt - W / 2); hi = np.searchsorted(tt, tt + W / 2, side="right")
    return (c[hi] - c[lo]) / np.maximum(hi - lo, 1)

def fold(y, cyc, ks):
    ph = cyc - cyc.min(); Phi = int(math.floor(ph.max())); g = ph < Phi
    S = np.bincount(np.floor(ph[g] * M).astype(np.int64), weights=y[g], minlength=Phi * M)
    nf = next_fast_len(PAD * Phi * M); P = np.abs(np.fft.rfft(S, n=nf))**2 / g.sum(); step = nf / (Phi * M)
    out = []; seen = set()
    for k in ks:
        if Phi / k < 20: continue
        m = int(round(nf / (M * k)))                                  # 1/k cycles per clock cycle
        if m in seen: continue
        seen.add(m)
        js = [int(round(u_ * step)) for u_ in list(range(-60, -4)) + list(range(5, 61))]
        js = [j for j in js if 0 < m + j < len(P) and abs(j) <= 0.15 * m]
        if len(js) < 20: continue
        n = len(js); r = P[m] / P[[m + j for j in js]].mean(); out.append((k, r, (1 + r / n) ** (-n)))
    return out

def job(args):
    q, d = args
    y = Y[q]; g = G[q]
    return q, d, fold(y, PH[g] * (1 + d), KS)

def daynotch(f_hz):
    a = abs(f_hz - round(f_hz * DAY) / DAY); b = abs(f_hz - round(f_hz * SIDD) / SIDD)
    return min(a, b) < NOTCH_HZ

if __name__ == "__main__":
    import warnings; warnings.filterwarnings("ignore")
    print("GOLF phase (26-yr, computed once)...", flush=True)
    tg, phm, gapm = golf_full("MEAN"); _, ph1, gap1 = golf_full("PM1"); _, ph2, gap2 = golf_full("PM2")
    print("NoRP 10-s bins 1996-2022...", flush=True)
    t, L = load_norp()
    inr = (t > tg[0]) & (t < tg[-1]); t, L = t[inr], L[inr]
    idx = np.clip(np.round((t - tg[0]) * 86400 / DTG).astype(np.int64), 0, len(tg) - 1)
    okc = ~(gapm[idx] | gap1[idx] | gap2[idx])
    PH = np.interp(t, tg, phm); dph = ((np.interp(t, tg, ph1) - np.interp(t, tg, ph2) + 0.5) % 1.0) - 0.5
    P_MEAN = (t[okc][-1] - t[okc][0]) * 86400 / (PH[okc][-1] - PH[okc][0])
    print(f"bins {len(t)}, with GOLF clock {okc.sum()} ({okc.sum()/NB:.0f} d); clock {PH[okc][-1]-PH[okc][0]:.0f} cycles, "
          f"mean period {P_MEAN:.1f} s; PM1-PM2 phase rms {np.std(dph[okc])*360:.1f} deg", flush=True)
    FREQS = [1000, 2000, 3750, 9400]; Y, G, RAW, KEEP = {}, {}, {}, {}
    for q in range(4):
        g = okc & np.isfinite(L[:, q]); tt = t[g]; x = L[g, q]
        yv = x - runmean(tt, x, 0.25)
        wi = np.floor(tt / 27.0).astype(np.int64); keep = np.ones(len(yv), bool)
        for w_ in np.unique(wi):
            m_ = wi == w_; r_ = yv[m_]; sg = 1.4826 * np.median(np.abs(r_ - np.median(r_)))
            keep[m_] = np.abs(r_) <= 5 * max(sg, 1e-12)
        gi = np.flatnonzero(g)[keep]; tt2 = t[gi]; x2 = L[gi, q]
        Y[q] = x2 - runmean(tt2, x2, 0.25); G[q] = gi
        print(f"  {FREQS[q]} MHz: {len(gi)} bins ({len(gi)/NB:.0f} d), clipped {1-keep.mean():.2%}, residual rms {np.std(Y[q]):.2e}", flush=True)
    with Pool(NPROC) as p: out = p.map(job, [(q, d) for q in range(4) for d in [0.0] + list(DELTAS)])
    R = {}
    for q, d, res in out: R.setdefault(q, {})[d] = [(k, r, pp, (1 + d) / (k * P_MEAN)) for k, r, pp in res]
    def lines(excl):
        Lq = {}
        for q in range(4):
            for d in DELTAS:
                if d == excl: continue
                Lq.setdefault(q, []).extend(f for k, r, pp, f in R[q][d] if k >= 2 and pp < LINE_P)
        return {q: np.array(v) for q, v in Lq.items()}
    SPAN = (t[-1] - t[0]) * 86400; TOL = 2.0 / SPAN
    def counted(d, Lq):
        return [(q, k, r, pp, f) for q in range(4) for k, r, pp, f in R[q][d]
                if k >= 2 and not daynotch(f) and not (len(Lq.get(q, [])) and np.min(np.abs(Lq[q] - f)) < TOL)]
    for q in range(4):
        k1 = [x for x in R[q][0.0] if x[0] == 1]
        if k1: print(f"  k=1 (the oscillation itself, not counted) {FREQS[q]} MHz: ratio {k1[0][1]:.1f}  p {k1[0][2]:.1e}")
    Lall = lines(None); kept = counted(0.0, Lall); thr = ALPHA / len(kept); Pv = np.array([x[3] for x in kept])
    print(f"clock-independent lines: {sum(len(v) for v in Lall.values())}; tests counted {len(kept)}; Bonferroni p < {thr:.2e}")
    print(f"null check: p<0.01 {100*np.mean(Pv<0.01):.2f}%  p<1e-3 {100*np.mean(Pv<1e-3):.3f}%")
    for q, k, r, pp, f in sorted(kept, key=lambda x: x[3])[:8]:
        print(f"  {FREQS[q]:5d} MHz  k={k:2d}  bit {1/f/60:6.1f} min  ratio {r:6.1f}  p {pp:.2e}  {'DETECTION' if pp < thr else ''}")
    fires, wmin = 0, []
    for d in DELTAS:
        kk = counted(d, lines(d)); mp = min(x[3] for x in kk); wmin.append(mp); fires += mp < ALPHA / len(kk)
    print(f"leave-one-out calibration: {fires}/{NW} wrong clocks fire; lowest wrong-clock minima {', '.join(f'{x:.1e}' for x in sorted(wmin)[:3])}")
    r2 = np.random.default_rng(3)
    for eps in EPS:
        hits = []
        for q in range(4):
            h = 0
            for _ in range(5):
                gi = G[q]; tt = t[gi]; u = eps * np.sin(2 * np.pi * PH[gi] / 4 + r2.uniform(0, 2 * np.pi))
                yi = Y[q] + u - runmean(tt, u, 0.25)
                res = [x for x in fold(yi, PH[gi], [4]) if x[0] == 4]
                h += bool(res) and res[0][2] < thr
            hits.append(f"{FREQS[q]}:{h}/5")
        print(f"  injection eps {eps:.0e} at k=4 (~{4*P_MEAN/60:.0f} min): recovered {', '.join(hits)}", flush=True)
