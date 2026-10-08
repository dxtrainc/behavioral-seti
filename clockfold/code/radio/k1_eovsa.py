#!/usr/bin/env python3
"""The global p-modes in EOVSA whole-Sun total power (radio/K1_EOVSA_PREREG.txt): 4 bands (1-3, 3-6, 6-10, 10-18 GHz),
per antenna/pol band mean of ln power over the registered channels, averaged over antennas and polarizations (no
cross-channel common-mode removal); GOLF MEAN phase; cleaning as control_k1_slides.py; exact Fourier sums; noise from
1,000 time slides; primary = bands combined by inverse variance, projected on 129 deg, one-sided slide p; injection of
1.3e-5 x 0.94 at 129 deg into the raw ln power of every used channel before cleaning.
Usage: k1_eovsa.py OUT.txt"""
import sys, os, glob, math, numpy as np
from multiprocessing import Pool
OUT = sys.argv[1]
RD = os.path.expanduser("~/radio/red"); sys.argv = ["fold_norp_pmode.py", RD, "8"]
sys.path.insert(0, os.path.expanduser("~/radio")); import fold_norp_pmode as F
from control_k1_slides import clean
import warnings; warnings.filterwarnings("ignore")
AD = os.path.expanduser("~/eovsa/q2_2019/auto"); CH = os.path.expanduser("~/eovsa/auto_char_Q2.npz"); ANTS = list(range(14))
BANDS = [(1, 3), (3, 6), (6, 10), (10, 18)]; PHI0 = math.radians(129.0); ATT = 0.94; A_INJ = 1.3e-5
def load(f):
    z = np.load(f)
    if str(z["source"]) != "Sun": return None
    P = z["P"].astype(np.float32); ants = z["ants"]; full = np.full((P.shape[0], 16, 2, P.shape[3]), np.nan, np.float32)
    full[:, ants[ants < 16]] = P[:, ants < 16]; return z["t60"], full, z["sfreq"]
tg, phm, gapm = F.golf_full("MEAN"); _, _, gap1 = F.golf_full("PM1"); _, _, gap2 = F.golf_full("PM2")
GAP = gapm | gap1 | gap2; U = np.exp(-2j * np.pi * phm).astype(np.complex64); NG = len(tg)
def bands_from(L, used, sf):
    out = []
    for lo, hi in BANDS:
        cols = []
        for a in range(L.shape[1]):
            for p in range(2):
                ch = used[a, p] & (sf >= lo) & (sf < hi)
                if not ch.any(): continue
                s = np.nanmean(L[:, a, p, ch], 1)
                if np.isfinite(s).mean() < 0.5: continue
                cols.append(s - np.nanmedian(s))
        out.append((np.nanmean(np.stack(cols, 1), 1), len(cols)))
    return out
if __name__ == "__main__":
    log = open(OUT, "w")
    def say(s): print(s, flush=True); log.write(s + "\n"); log.flush()
    files = sorted(glob.glob(os.path.join(AD, "IDB*.npz")))
    with Pool(24) as pool: parts = [r for r in pool.map(load, files, chunksize=20) if r is not None]
    t = np.concatenate([p[0] for p in parts]) - 2455197.5; X = np.concatenate([p[1] for p in parts])[:, ANTS]; sf = parts[0][2]
    o = np.argsort(t); t, X = t[o], X[o]
    if sf.max() > 1e3: sf = sf / 1e9 if sf.max() > 1e6 else sf / 1e3              # to GHz
    C = np.load(CH); rfi, comp = C["rfi_frac"][ANTS], C["completeness"][ANTS]
    used = (comp > 0.5) & ~(rfi > 0.01) & ~(np.nanmedian(C["rfi_frac"], (0, 1)) > 0.01)[None, None, :]
    L = np.log(np.where(X > 0, X, np.nan)).astype(np.float32); del X
    say(f"EOVSA total power: {len(parts)} solar scans, {len(t)} minutes ({t[0]:.2f}..{t[-1]:.2f} d); channel range {sf.min():.2f}-{sf.max():.2f} GHz; "
        f"used channels per antenna/pol median {int(np.median(used.sum(2)))}")
    i_all = np.round((t - tg[0]) * 86400 / F.DTG).astype(np.int64); inr = (i_all >= 0) & (i_all < NG)
    ok_g = inr & ~GAP[np.clip(i_all, 0, NG - 1)]; psi = np.interp(t, tg, phm)
    def series(Lx):
        S = []
        for (lo, hi), (x, ncol) in zip(BANDS, bands_from(Lx, used, sf)):
            g = ok_g & np.isfinite(x); tt, y = clean(t[g], x[g].astype(float)); i0 = np.round((tt - tg[0]) * 86400 / F.DTG).astype(np.int64)
            S.append((y.astype(np.float32), i0, ncol))
        return S
    def stats(S, shift):
        z = []
        for y, i0, _ in S:
            i = i0 + shift; v = (i >= 0) & (i < NG); v[v] &= ~GAP[i[v]]
            z.append(2 * np.mean(y[v] * U[i[v]]) if v.sum() >= 0.5 * len(y) else np.nan)   # slide outside GOLF's span -> unusable
        return np.array(z)
    S0 = series(L)
    for (lo, hi), (y, i0, ncol) in zip(BANDS, S0): say(f"  band {lo}-{hi} GHz: {ncol} antenna-pol series averaged, {len(y)} minutes after cleaning, rms {np.std(y):.2e}")
    zt = stats(S0, 0)
    rng = np.random.default_rng(7); day = int(86400 / F.DTG); NS = 1000
    shifts = rng.integers(1 * day, 5 * 365 * day, NS) * rng.choice([-1, 1], NS)
    SL = np.array([stats(S0, int(s)) for s in shifts])                                   # (NS, bands)
    SL = SL[np.isfinite(SL).all(1)]; NS = len(SL); say(f"slides usable (>= half the minutes inside GOLF's span): {NS} of 1000")
    sig = np.sqrt(np.mean(np.abs(SL)**2, 0) / 2)
    for b, (lo, hi) in enumerate(BANDS):
        say(f"  {lo:2d}-{hi:2d} GHz: amplitude {abs(zt[b])/ATT:.2e} +- {sig[b]/ATT:.1e} (fraction of power, 60-s corrected), phase {np.degrees(np.angle(zt[b])) % 360:5.0f} deg, "
            f"|z|/sigma_slide {abs(zt[b])/sig[b]:.2f}, slides >= {int(np.sum(np.abs(SL[:, b]) >= abs(zt[b])))}/{NS}")
    w = 1 / sig**2; zc = (w * zt).sum() / w.sum(); sc = 1 / math.sqrt(w.sum())
    Zs = ((SL * w).sum(1) / w.sum() * np.exp(-1j * PHI0)).real / sc; Z = (zc * np.exp(-1j * PHI0)).real / sc
    pZ = (np.sum(Zs >= Z) + 1) / (NS + 1); proj = (zc * np.exp(-1j * PHI0)).real / ATT; ul95 = proj + 1.645 * sc / ATT
    say(f"COMBINED: amplitude {abs(zc)/ATT:.2e} at {np.degrees(np.angle(zc)) % 360:.0f} deg; projected on 129 deg {proj:+.2e} +- {sc/ATT:.1e}; "
        f"Z = {Z:+.2f} (slide p {pZ:.3f}; slide Z mean {Zs.mean():+.2f} sd {Zs.std():.2f}); 95% upper limit {ul95:.2e}")
    # injection: A cos(2 pi phi + 129 deg) of the power (x 0.94 for the 60-s mean) into the raw ln power, before cleaning
    inj = (A_INJ * ATT * np.cos(2 * np.pi * psi + PHI0)).astype(np.float32)
    Si = series(L + inj[:, None, None, None]); zi = stats(Si, 0); zci = (w * zi).sum() / w.sum(); Zi = (zci * np.exp(-1j * PHI0)).real / sc
    pZi = (np.sum(Zs >= Zi) + 1) / (NS + 1)
    say(f"INJECTION 1.3e-5 at 129 deg: Z = {Zi:+.2f} (slide p {pZi:.3f}); recovered amplitude {abs(zci)/ATT:.2e} at {np.degrees(np.angle(zci)) % 360:.0f} deg")
    if pZ < 0.01 and abs(proj - A_INJ) <= 2 * sc / ATT: v = "CONFIRMED: the p-modes are seen by a third instrument (registered criteria)"
    elif ul95 < 0.5e-5 and pZi < 0.01: v = "IN TENSION with NoRP/RSTN (registered criteria)"
    else: v = "INCONCLUSIVE: not sensitive enough to confirm or contradict (registered criteria)"
    say(f"OUTCOME: {v}")
