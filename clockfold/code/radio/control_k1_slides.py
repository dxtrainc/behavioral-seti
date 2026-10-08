#!/usr/bin/env python3
"""Empirical false-alarm rate for the k = 1 (p-mode) trace in whole-Sun microwave flux, by TIME SLIDES (2026-09-27).
The GOLF p-mode phase is shifted against the radio data by random offsets (1 d to 5 yr, either sign; p-mode phase memory is
~days), which destroys any real phase lock but keeps every property of the noise. The identical statistic is recomputed for
each slide; the fraction of slides at least as extreme is the false-alarm probability.
Series: RSTN 2695/4995/8800/15400 MHz at 4 sites and NoRP 9.4 GHz, 1996-2022, 10-s bins, cleaned exactly as
check_rstn_k1.py / check_norp_k1.py. Per series: complex amplitude z = 2 <y exp(-2 pi i phase)>, sigma = rms sqrt(2/N).
RSTN statistic, per frequency: inverse-variance weighted mean of the sites' z, projected on the NoRP phase (129 deg, fixed
before RSTN was examined): Z = Re(z e^{-i 129 deg}) / sigma. Pre-stated test: 4995 + 8800 MHz combined.
NoRP statistic: |z| / sigma at 9.4 GHz (phase-free, as its p = 1.7e-4 was).
Usage: control_k1_slides.py RED_DIR [NSLIDES]"""
import sys, os, glob, math, numpy as np
RD = sys.argv[1]; NS = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
sys.argv = ["fold_norp_pmode.py", RD, "8"]
import fold_norp_pmode as F
from check_rstn_k1 import bins10, SITES, QS
PHI0 = math.radians(129.0)
def clean(tt, x):
    yv = x - F.runmean(tt, x, 0.25); wi = np.floor(tt / 27.0).astype(np.int64); keep = np.ones(len(yv), bool)
    for w_ in np.unique(wi):
        m_ = wi == w_; r_ = yv[m_]; sg = 1.4826 * np.median(np.abs(r_ - np.median(r_))); keep[m_] = np.abs(r_) <= 5 * max(sg, 1e-12)
    tt, x = tt[keep], x[keep]; return tt, x - F.runmean(tt, x, 0.25)
if __name__ == "__main__":
    import warnings; warnings.filterwarnings("ignore")
    tg, phm, gapm = F.golf_full("MEAN"); _, _, gap1 = F.golf_full("PM1"); _, _, gap2 = F.golf_full("PM2")
    gap = gapm | gap1 | gap2; U = np.exp(-2j * np.pi * phm).astype(np.complex64); NG = len(tg)
    series = []                                                           # (label, freq, y, idx0)
    def add(label, fq, t, x):
        g = np.isfinite(x) & (t > tg[0]) & (t < tg[-1]); t, x = t[g], x[g]
        i0 = np.round((t - tg[0]) * 86400 / F.DTG).astype(np.int64); ok = ~gap[i0]; t, x = t[ok], x[ok]
        tt, y = clean(t, x); i0 = np.round((tt - tg[0]) * 86400 / F.DTG).astype(np.int64)
        series.append((label, fq, y.astype(np.float32), i0)); print(f"  {label} {fq}: {len(y)} bins", flush=True)
    for site in SITES:
        t, V = bins10(site)
        for q, fq in QS.items(): add(site, fq, t, V[q])
    t, L = F.load_norp(); add("nobeyama", 9400.0, t, L[:, 3])
    def stats(shift):
        z, s = [], []
        for label, fq, y, i0 in series:
            i = i0 + shift; v = (i >= 0) & (i < NG)
            v[v] &= ~gap[i[v]]
            yy = y[v]; zz = 2 * np.mean(yy * U[i[v]]); z.append(zz); s.append(float(np.std(yy) * math.sqrt(2 / max(len(yy), 1))))
        z, s = np.array(z), np.array(s); out = {}
        for fq in QS.values():
            m = np.array([(sr[0] != "nobeyama") and sr[1] == fq for sr in series]); w = 1 / s[m]**2
            zm = (w * z[m]).sum() / w.sum(); out[fq] = ((zm * np.exp(-1j * PHI0)).real * math.sqrt(w.sum()), w.sum(), (zm * np.exp(-1j * PHI0)).real)
        pair = [out[4995], out[8800]]; W = pair[0][1] + pair[1][1]
        out["pair"] = (pair[0][2] * pair[0][1] + pair[1][2] * pair[1][1]) / W * math.sqrt(W)
        mN = np.array([sr[0] == "nobeyama" for sr in series]); out["norp"] = abs(z[mN][0]) / s[mN][0]
        return out
    true = stats(0)
    print("TRUE: " + ", ".join(f"{fq} MHz Z {true[fq][0]:+.2f}" for fq in QS.values()) + f"; 4995+8800 Z {true['pair']:+.2f}; NoRP 9.4 GHz |z|/sigma {true['norp']:.2f}", flush=True)
    rng = np.random.default_rng(7); day = int(86400 / F.DTG)
    shifts = rng.integers(1 * day, 5 * 365 * day, NS) * rng.choice([-1, 1], NS)
    S = {k: [] for k in list(QS.values()) + ["pair", "norp"]}
    for j, sh in enumerate(shifts, 1):
        o = stats(int(sh))
        for fq in QS.values(): S[fq].append(o[fq][0])
        S["pair"].append(o["pair"]); S["norp"].append(o["norp"])
        if j % 100 == 0 or j == NS:
            print(f"  {j}/{NS} slides: pair Z >= true in {np.sum(np.array(S['pair']) >= true['pair'])}, "
                  f"NoRP |z|/sigma >= true in {np.sum(np.array(S['norp']) >= true['norp'])}", flush=True)
    print("RESULT (fraction of slides at least as extreme; one-sided for projections):")
    for fq in QS.values():
        a = np.array(S[fq]); print(f"  {fq:5d} MHz: Z {true[fq][0]:+.2f}; slides >= : {np.sum(a >= true[fq][0])}/{NS}; slide Z mean {a.mean():+.2f} sd {a.std():.2f}")
    a = np.array(S["pair"]); print(f"  4995+8800 (pre-stated): Z {true['pair']:+.2f}; slides >= : {np.sum(a >= true['pair'])}/{NS}; slide Z mean {a.mean():+.2f} sd {a.std():.2f}")
    a = np.array(S["norp"]); print(f"  NoRP 9.4 GHz |z|/sigma {true['norp']:.2f}; slides >= : {np.sum(a >= true['norp'])}/{NS}; slide mean {a.mean():.2f} sd {a.std():.2f}")
