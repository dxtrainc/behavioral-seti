#!/usr/bin/env python3
"""Slide-calibrated significances for every row of the RNAAS Table 1 (2026-10-01). Same data, clock, cleaning and slides as
control_k1_slides.py (GOLF MEAN phase; 10-s bins; 0.25-d detrend + 5-sigma clip; shifts 1 d to 5 yr, either sign, rng 7),
extended to all four NoRP frequencies. Per row: z = 2 <y exp(-2 pi i phase)> (exact Fourier sum, no binning); RSTN rows =
inverse-variance combination of the four stations. Noise is calibrated from the row's own 1000 slides:
sigma_slide = sqrt(<|z_slide|^2> / 2); significance = |z| / sigma_slide, Rayleigh p = exp(-(|z|/sigma_slide)^2 / 2), and
the empirical count of slides with |z| >= |z_true|. The white-noise |z|/sigma of the draft table is shown for comparison."""
import sys, os, math, numpy as np
from multiprocessing import Pool
RD = os.path.expanduser("~/radio/red"); sys.argv = ["fold_norp_pmode.py", RD, "8"]
sys.path.insert(0, os.path.expanduser("~/radio")); import fold_norp_pmode as F
from check_rstn_k1 import bins10, SITES, QS
from control_k1_slides import clean
import warnings; warnings.filterwarnings("ignore")
tg, phm, gapm = F.golf_full("MEAN"); _, _, gap1 = F.golf_full("PM1"); _, _, gap2 = F.golf_full("PM2")
GAP = gapm | gap1 | gap2; U = np.exp(-2j * np.pi * phm).astype(np.complex64); NG = len(tg); del phm
SER = []
def add(label, fq, t, x):
    g = np.isfinite(x) & (t > tg[0]) & (t < tg[-1]); t, x = t[g], x[g]
    i0 = np.round((t - tg[0]) * 86400 / F.DTG).astype(np.int64); ok = ~GAP[i0]; t, x = t[ok], x[ok]
    tt, y = clean(t, x); SER.append((label, fq, y.astype(np.float32), np.round((tt - tg[0]) * 86400 / F.DTG).astype(np.int64)))
for site in SITES:
    t, V = bins10(site)
    for q, fq in QS.items(): add(site, fq, t, V[q])
t, L = F.load_norp()
for q, fq in enumerate([1000.0, 2000.0, 3750.0, 9400.0]): add("nobeyama", fq, t, L[:, q])
del t, L
ROWS = [("NoRP", f) for f in (1000.0, 2000.0, 3750.0, 9400.0)] + [("RSTN", float(f)) for f in QS.values()]
def stats(shift):
    z, s = [], []
    for label, fq, y, i0 in SER:
        i = i0 + shift; v = (i >= 0) & (i < NG); v[v] &= ~GAP[i[v]]; yy = y[v]
        z.append(2 * np.mean(yy * U[i[v]])); s.append(float(np.std(yy) * math.sqrt(2 / max(len(yy), 1))))
    z, s = np.array(z), np.array(s); out = []
    for net, fq in ROWS:
        m = np.array([(sr[0] == "nobeyama") == (net == "NoRP") and sr[1] == fq for sr in SER]); w = 1 / s[m]**2
        out.append(((w * z[m]).sum() / w.sum(), 1 / math.sqrt(w.sum())))
    return out
if __name__ == "__main__":
    true = stats(0)
    rng = np.random.default_rng(7); day = int(86400 / F.DTG); NS = 1000
    shifts = rng.integers(1 * day, 5 * 365 * day, NS) * rng.choice([-1, 1], NS)
    with Pool(24) as p: SL = p.map(stats, [int(s) for s in shifts], chunksize=4)
    print(f"{'row':16s} {'amp':>9s} {'phase':>6s} {'|z|/sig_white':>13s} {'sig_slide/sig_white':>19s} {'|z|/sig_slide':>13s} {'Rayleigh p':>10s} {'slides >=':>9s}")
    for j, (net, fq) in enumerate(ROWS):
        z, sw = true[j]; zs = np.array([abs(o[j][0]) for o in SL]); ss = math.sqrt(np.mean(zs**2) / 2)
        print(f"{net} {fq:7.0f} MHz {abs(z):9.2e} {np.degrees(np.angle(z)) % 360:5.0f}d {abs(z)/sw:13.2f} {ss/sw:19.2f} {abs(z)/ss:13.2f} {math.exp(-(abs(z)/ss)**2/2):10.1e} {int(np.sum(zs >= abs(z))):5d}/{NS}", flush=True)
