#!/usr/bin/env python3
"""[ERRATUM RERUN copy, ERRATUM_CLOCKS_PREREG.txt: true-orbit synodic + sidereal clocks, injections on carr/eq/eqS] Structure tests on the k = 1 (p-mode) carrier in whole-Sun microwave flux, as pre-registered in
K1_STRUCTURE_PREREG.txt (sha256 3bf9dcac..., 2026-09-27T14:11). Order: T4, T1 (NoRP), T1 confirmation (RSTN), T2, T3.
Data, cleaning and clock exactly as check_norp_k1.py / check_rstn_k1.py / control_k1_slides.py.
Usage: k1_structure.py RED_DIR"""
import sys, os, glob, math, numpy as np
RD = sys.argv[1]
sys.argv = ["fold_norp_pmode.py", RD, "8"]
import fold_norp_pmode as F
from check_rstn_k1 import bins10, SITES, QS
from scipy.stats import f as fdist, chi2
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from carrington import L0_deg
ALPHA, M = 0.01, 2048; PHI0 = math.radians(129.0); A0 = 1.3e-5
J = np.concatenate([np.arange(-60, -4), np.arange(5, 61)])
import sys as _s, os as _o; _s.path.insert(0, _o.path.expanduser("~/radio")); import clocks_true as CT
RATE = dict(CT.RATE)   # ERRATUM_CLOCKS_PREREG: true-orbit synodic + sidereal clocks
rng0 = np.random.default_rng(11); SC = np.concatenate([[1.0], 1 + rng0.choice([-1, 1], 40) * rng0.uniform(0.015, 0.025, 40)])
NOTCH = 2.5 / 27.0; SIDDAY = 0.99727; T_EPOCH = -4983.0                     # GOLF start (1996-04-11), days since 2010
def clean(tt, x):
    yv = x - F.runmean(tt, x, 0.25); wi = np.floor(tt / 27.0).astype(np.int64); keep = np.ones(len(yv), bool)
    for w_ in np.unique(wi):
        m_ = wi == w_; r_ = yv[m_]; sg = 1.4826 * np.median(np.abs(r_ - np.median(r_))); keep[m_] = np.abs(r_) <= 5 * max(sg, 1e-12)
    tt, x = tt[keep], x[keep]; return tt, x - F.runmean(tt, x, 0.25)
def rot_phase(t):
    L0 = L0_deg(t); frac = (-L0 / 360.0) % 1.0; phic = frac + np.round(t / 27.2753 - frac)
    e = L0_deg(np.array([T_EPOCH])); fe = (-e / 360.0) % 1.0; pe = (fe + np.round(T_EPOCH / 27.2753 - fe))[0]
    return CT.bases(t - T_EPOCH, phic - pe)
def daynotch(f):
    a = np.abs(f - np.round(f)); b = np.abs(f - np.round(f * SIDDAY) / SIDDAY); return (np.minimum(a, b) < NOTCH) & (f > 0.5)
def ms_for(c): m = np.arange(8, 513); return m[1 / (m * RATE[c]) < 3.5]
def t1_tests(u, w, psi, ms, PHI):
    """Complex fold of the demodulated series u (weights w) on clock phase psi (cycles from the common epoch)."""
    keep = (psi >= 0) & (psi < PHI); b = np.floor(psi[keep] * M).astype(np.int64)
    Sr = np.bincount(b, weights=(w * u.real)[keep], minlength=PHI * M); Si = np.bincount(b, weights=(w * u.imag)[keep], minlength=PHI * M)
    P = np.abs(np.fft.fft(Sr + 1j * Si))**2; N = len(P)
    pp = lambda k: P[k % N]
    out = []
    for m in ms:
        c = m * PHI; js = [j for j in J if (c + j) % PHI != 0]
        num = pp(c) + pp(-c); den = np.mean([pp(c + j) + pp(-c - j) for j in js]); r = num / den
        out.append(float(fdist.sf(r, 4, 4 * len(js))))
    return np.array(out)
if __name__ == "__main__":
    import warnings; warnings.filterwarnings("ignore")
    tg, phm, gapm = F.golf_full("MEAN"); _, _, gap1 = F.golf_full("PM1"); _, _, gap2 = F.golf_full("PM2")
    gap = gapm | gap1 | gap2; U = np.exp(-2j * np.pi * phm).astype(np.complex64); NG = len(tg)
    def prep(t, x):
        g = np.isfinite(x) & (t > tg[0]) & (t < tg[-1]); t, x = t[g], x[g]
        i0 = np.round((t - tg[0]) * 86400 / F.DTG).astype(np.int64); ok = ~gap[i0]; t, x = t[ok], x[ok]
        tt, y = clean(t, x); return tt, y, np.round((tt - tg[0]) * 86400 / F.DTG).astype(np.int64)
    def carrier(y, i0, shift=0):
        i = i0 + shift; v = (i >= 0) & (i < NG); v[v] &= ~gap[i[v]]
        return 2 * np.mean(y[v] * U[i[v]]), float(np.std(y[v]) * math.sqrt(2 / v.sum()))
    # ---- NoRP with vfrac (10-s bins) ----
    T, LI, LV = [], [], []
    for f in sorted(glob.glob(os.path.join(RD, "norp_*.npz"))):
        yr = int(f[-8:-4])
        if yr < 1996 or yr > 2022: continue
        z = np.load(f); t = z["t"]; fl = z["flag"]
        b = np.floor(t * F.NB).astype(np.int64); u_, inv = np.unique(b, return_inverse=True); T.append((u_ + 0.5) / F.NB)
        for arr, dst in ((z["logI"], LI), (z["vfrac"], LV)):
            x = np.where(fl, np.nan, arr).astype(float); row = np.empty((len(u_), 4))
            for q in range(4):
                g = np.isfinite(x[:, q]); c = np.bincount(inv[g], minlength=len(u_)); s = np.bincount(inv[g], weights=x[g, q], minlength=len(u_))
                row[:, q] = np.where(c >= 5, s / np.maximum(c, 1), np.nan)
            dst.append(row)
    T = np.concatenate(T); LI = np.concatenate(LI); LV = np.concatenate(LV)
    FR = [1.0, 2.0, 3.75, 9.4]
    NI = [prep(T, LI[:, q]) for q in range(4)]; NV = [prep(T, LV[:, q]) for q in range(4)]
    print("NoRP loaded", flush=True)
    rng = np.random.default_rng(17); day = int(86400 / F.DTG)
    slides = lambda n: rng.integers(1 * day, 5 * 365 * day, n) * rng.choice([-1, 1], n)
    # ---- T4 ----
    print("\n=== T4: k=1 in circular polarization V/I (NoRP), 200 time slides ===")
    sl = slides(200)
    for q in range(4):
        tt, y, i0 = NV[q]; z, s = carrier(y, i0); zi, si = carrier(NI[q][1], NI[q][2])
        st = np.array([abs(carrier(y, i0, int(h))[0]) / carrier(y, i0, int(h))[1] for h in sl])
        print(f"  {FR[q]:5} GHz  V/I: |z|/sigma {abs(z)/s:.2f} (amp {abs(z):.2e}, phase {math.degrees(np.angle(z))%360:.0f} deg; "
              f"slides >= : {np.sum(st >= abs(z)/s)}/200)   I: |z|/sigma {abs(zi)/si:.2f}", flush=True)
    # ---- T1 on NoRP 9.4 GHz ----
    print("\n=== T1: carrier modulated by a rotation clock? (NoRP 9.4 GHz) ===")
    tt, y, i0 = NI[3]; u = y * U[i0]; w = np.ones(len(y)); PSI = rot_phase(tt)
    span = tt[-1] - tt[0]; TOL = 2.0 / span; PHI = {c: int(math.floor(PSI[c].max())) for c in RATE}
    res = {c: [t1_tests(u, w, PSI[c] * sc, ms_for(c), PHI[c]) for sc in SC] for c in RATE}
    def lines(excl):
        return np.array([m * sc * RATE[c] for c in RATE for si, sc in enumerate(SC) if si > 0 and si != excl
                         for m, p in zip(ms_for(c), res[c][si]) if p < 1e-4])
    def counted(si, L, R=res):
        out = []
        for c in RATE:
            ms = ms_for(c); f = ms * SC[si] * RATE[c]
            bad = daynotch(f) | ((np.min(np.abs(L[:, None] - f[None, :]), 0) < TOL) if len(L) else False)
            out += [(c, int(m), float(p), float(ff)) for m, p, ff, bb in zip(ms, R[c][si], f, bad) if not bb]
        return out
    kept = counted(0, lines(None)); thr = ALPHA / len(kept); Pv = np.array([x[2] for x in kept])
    print(f"  tests counted {len(kept)}; Bonferroni p < {thr:.2e}; null check p<0.01 {100*np.mean(Pv<0.01):.2f}%  p<1e-3 {100*np.mean(Pv<1e-3):.3f}%")
    top = sorted(kept, key=lambda x: x[2])[:6]
    for c, m, p, f in top: print(f"    {c:4s} m={m:3d}  period {24/f:6.2f} h  p {p:.2e}  {'PASSES' if p < thr else ''}")
    fires = sum(min(x[2] for x in counted(si, lines(si))) < thr for si in range(1, len(SC)))
    print(f"  leave-one-out calibration: {fires}/40 wrong clocks fire")
    # ---- MASKED_CANDIDATE_PREREG.txt (Test 26): true-clock tests removed by the wrong-clock line mask
    LPL = [(m * sc * RATE[c], p) for c in RATE for si, sc in enumerate(SC) if si > 0 for m, p in zip(ms_for(c), res[c][si]) if p < 1e-4]
    LF = np.array([a for a, b in LPL]); LPv = np.array([b for a, b in LPL]); nmask = 0; flagged = []
    for c in RATE:
        ms = ms_for(c)
        for m, p, ff in zip(ms, res[c][0], ms * RATE[c]):
            if p >= thr or daynotch(np.array([ff]))[0] or not len(LF): continue
            near = np.abs(LF - ff) < TOL
            if not near.any(): continue
            nmask += 1; lmin = LPv[near].min()
            if p <= 1e-3 * lmin: flagged.append((c, int(m), float(p), float(ff), float(lmin)))
    print(f"  MASKED (Test 26): {nmask} true tests below the threshold ({thr:.1e}) removed by the line mask; masked candidates: {len(flagged)}", flush=True)
    for c, m, p, ff, lmin in sorted(flagged, key=lambda x: x[2])[:10]:
        print(f"    MASKED CANDIDATE {c:5s} m={m:3d} period {24/ff:6.2f} h  p {p:.1e}  (masking line p {lmin:.1e})", flush=True)
    smin = []
    for h in slides(20):
        ish = i0 + int(h); v = (ish >= 0) & (ish < len(U)); v[v] &= ~gap[ish[v]]
        us = np.where(v, y * U[np.clip(ish, 0, len(U) - 1)], 0); ws = v.astype(float)
        Rs = {c: [t1_tests(us, ws, PSI[c], ms_for(c), PHI[c])] + [None] * 40 for c in RATE}
        ks = [p for c in RATE for m, p, ff in zip(ms_for(c), Rs[c][0], ms_for(c) * RATE[c]) if not daynotch(np.array([ff]))[0]]
        smin.append(min(ks))
    print(f"  time-slide control (carrier destroyed): {np.sum(np.array(smin) < thr)}/20 slides pass the threshold; lowest {min(smin):.1e}")
    r2 = np.random.default_rng(5); th = math.radians(129.0)
    for cI in CT.INJ:
        mi = CT.k_same(cI, 128)
        for label, gfun in (("100% on/off keyed", lambda ps: (np.sin(2 * np.pi * mi * ps + r2.uniform(0, 6.28)) > 0).astype(float)),
                            ("50% amplitude-modulated", lambda ps: 1 + 0.5 * np.sin(2 * np.pi * mi * ps + r2.uniform(0, 6.28)))):
            hit = 0
            for _ in range(5):
                phi_p = -np.angle(U[i0]) / (2 * np.pi)
                yi = y + A0 * np.cos(2 * np.pi * phi_p + th) * gfun(PSI[cI])
                hit += t1_tests(yi * U[i0], w, PSI[cI], np.array([mi]), PHI[cI])[0] < thr
            print(f"  injection {label} carrier (amp {A0:.1e}) at {cI} m={mi} (5.1 h): recovered {hit}/5", flush=True)
    # ---- RSTN (for T1 confirmation and T3) ----
    RS = {q: [] for q in QS}
    for site in SITES:
        t, V = bins10(site)
        for q in QS:
            tt_, y_, i0_ = prep(t, V[q]); RS[q].append((tt_, y_, i0_))
    print("RSTN loaded", flush=True)
    print("\n=== T1 confirmation: RSTN 8800 + 4995 MHz (sites and frequencies inverse-variance weighted), at NoRP's leading tests ===")
    uu, ww, tt_all = [], [], []
    for q in (5, 6):
        for tt_, y_, i0_ in RS[q]:
            s2 = np.var(y_); uu.append(y_ * U[i0_]); ww.append(np.full(len(y_), 1 / s2)); tt_all.append(tt_)
    uu = np.concatenate(uu); ww = np.concatenate(ww); ww /= ww.mean(); tt_all = np.concatenate(tt_all); PSR = rot_phase(tt_all)
    for c, m, p, f in top[:3]:
        pr = t1_tests(uu, ww, PSR[c], np.array([m]), int(math.floor(PSR[c].max())))[0]
        print(f"    {c:4s} m={m:3d}: NoRP p {p:.1e}; RSTN p {pr:.1e}", flush=True)
    # ---- T2 ----
    print("\n=== T2: is the carrier constant in time? (NoRP 9.4 GHz) ===")
    tt, y, i0 = NI[3]; rot = np.floor(PSI["carr"]).astype(np.int64); zz, ss, aa = [], [], []
    xraw = LI[:, 3]
    for r_ in np.unique(rot):
        m_ = rot == r_
        if m_.sum() < 20000: continue
        z, s = carrier(y[m_], i0[m_]); zz.append(z); ss.append(s)
    zz, ss = np.array(zz), np.array(ss); wv = 1 / ss**2; zbar = (wv * zz).sum() / wv.sum()
    chi = float((np.abs(zz - zbar)**2 / ss**2).sum()); dof = 2 * (len(zz) - 1)
    proj = (zz * np.exp(-1j * np.angle(zbar))).real
    print(f"  {len(zz)} rotations; weighted carrier {abs(zbar):.2e} at {math.degrees(np.angle(zbar))%360:.0f} deg; "
          f"chi2 of constant model {chi:.0f} / {dof} dof (p {chi2.sf(chi, dof):.2f}); per-rotation SNR ~{abs(zbar)/np.median(ss):.2f}")
    print(f"  phase-flip check: fraction of rotations with negative projection on the mean phase {np.mean(proj < 0):.2f} "
          f"(noise alone ~0.5 at this SNR; a coherent carrier lowers it slightly)")
    yrs = np.floor((tt - T_EPOCH) / 365.25).astype(int)
    print("  per year (amp x1e-5, phase deg, sigma x1e-5):")
    rows = []
    for yy in np.unique(yrs):
        m_ = yrs == yy; z, s = carrier(y[m_], i0[m_]); rows.append(f"{1996+yy}: {abs(z)*1e5:.1f},{math.degrees(np.angle(z))%360:.0f},{s*1e5:.1f}")
    for k in range(0, len(rows), 5): print("    " + "   ".join(rows[k:k + 5]))
    # ---- T3 ----
    print("\n=== T3: carrier spectrum across frequency ===")
    for q in range(4):
        z, s = carrier(NI[q][1], NI[q][2]); print(f"  NoRP {FR[q]*1000:6.0f} MHz: amp {abs(z):.2e} +- {s:.1e}  phase {math.degrees(np.angle(z))%360:4.0f} deg  ({abs(z)/s:.1f} sigma)")
    for q, fq in QS.items():
        zs = [carrier(y_, i0_) for tt_, y_, i0_ in RS[q]]; w_ = np.array([1 / s**2 for z, s in zs]); zm = (w_ * np.array([z for z, s in zs])).sum() / w_.sum()
        s = 1 / math.sqrt(w_.sum()); print(f"  RSTN {fq:6d} MHz: amp {abs(zm):.2e} +- {s:.1e}  phase {math.degrees(np.angle(zm))%360:4.0f} deg  ({abs(zm)/s:.1f} sigma)", flush=True)
    print("\nDONE")
