#!/usr/bin/env python3
"""D12 SENSITIVITY (D12_PREREG.txt SENSITIVITY + Amendments 1-2): n synthetic events added to the REAL data at 5 random target
stars and at the Sun; directions scattered around the target with angular errors resampled from real events of similar
declination; energies from the sample reweighted to E^-2 (weights ~ E^1.7 relative to the sample) or a 0.1-dex line;
times uniform over the recorded events (T1, T4), in a 10-day burst (T2), or 100% modulated at Carrington k = 4 (T3, Sun).
Recovered = p below the final threshold 5.6e-7 at the injected test in 5 of 5 trials. T1 also as an E^-2 flux via the
published effective areas."""
import os, sys, glob, json, io, pickle, numpy as np
from scipy.stats import poisson
sys.argv = ["x", "0", "/dev/null"]; src = open(os.path.expanduser("~/d12/d12_run.py")).read()
exec(src.split("res = dict(scr=SCR,")[0])                                                # data, cones, clocks, helpers (SCR = 0: real)
exec("def sun_radec" + src.split("def sun_radec")[1].split("sra, sdec = sun_radec(mjd)")[0])          # the Sun ephemeris
exec("def rayleigh" + src.split("def rayleigh")[1].split("def fold_set")[0]); CL = list(FL.RATE.keys()); KS = np.arange(1, 65)
THR = 5.603e-07; NS = [1, 2, 3, 5, 7, 10, 15, 20, 30, 50, 70, 100, 150, 200, 300, 500]; rng = np.random.default_rng(20261016)
w_e2 = 10 ** (1.7 * logE); w_e2 /= w_e2.sum()
def scatter(ra0, dec0, sig):                                                            # 2-D Gaussian offsets on the sphere
    th = np.abs(rng.normal(0, 1, len(sig)) + 1j * rng.normal(0, 1, len(sig))) * sig * RAD / np.sqrt(2) * np.sqrt(2)
    ph = rng.uniform(0, 2 * np.pi, len(sig)); d0 = dec0 * RAD
    dec_ = np.arcsin(np.sin(d0) * np.cos(th) + np.cos(d0) * np.sin(th) * np.cos(ph))
    ra_ = ra0 * RAD + np.arctan2(np.sin(ph) * np.sin(th) * np.cos(d0), np.cos(th) - np.sin(d0) * np.sin(dec_))
    return (np.degrees(ra_) % 360), np.degrees(dec_)
def evaluate(kind, tgt, n, line=None):
    """returns the p of the injected test with n events added"""
    global ra, dec, mjd, logE, aerr, R, sd, cd, cosR, ORD, MJDS
    base = (ra, dec, mjd, logE, aerr)
    if tgt == "sun": t_i = mjd[rng.integers(0, len(mjd), n)]
    elif kind == "burst": t0 = rng.uniform(mjd.min(), mjd.max() - 10); t_i = rng.uniform(t0, t0 + 10, n)
    else: t_i = mjd[rng.integers(0, len(mjd), n)]
    if kind == "clock":                                                                 # keep only "on" phases of carr k = 4
        keep = []
        while len(keep) < n:
            tt = mjd[rng.integers(0, len(mjd), 4 * n)]; ph = np.asarray(FL.phases(tt - 55197.0, False)["carr"], float)
            keep += list(tt[np.sin(2 * np.pi * 4 * ph) > 0])
        t_i = np.array(keep[:n])
    if tgt == "sun": ra0, dec0 = sun_radec(t_i)
    else: ra0, dec0 = np.full(n, SRA[tgt]), np.full(n, SDEC[tgt])
    band = np.flatnonzero(np.abs(dec - dec0.mean()) < 3)
    don = band[rng.choice(len(band), n, p=w_e2[band] / w_e2[band].sum())]
    ae = aerr[don]; le = logE[don] if line is None else rng.uniform(line - 0.05, line + 0.05, n)
    rr, dd = zip(*[scatter(ra0[j], dec0[j], np.array([ae[j]])) for j in range(n)]); rr = np.concatenate(rr); dd = np.concatenate(dd)
    ra = np.concatenate([base[0], rr]); dec = np.concatenate([base[1], dd]); mjd = np.concatenate([base[2], t_i])
    logE = np.concatenate([base[3], le]); aerr = np.concatenate([base[4], ae])
    R = np.maximum(1.5 * aerr, 0.5) * RAD; sd, cd = np.sin(dec * RAD), np.cos(dec * RAD); cosR = np.cos(R); ORD = np.argsort(mjd); MJDS = mjd[ORD]
    try:
        if tgt == "sun":
            s_ra, s_dec = sun_radec(mjd); s0, c0 = np.sin(s_dec * RAD), np.cos(s_dec * RAD)
            inc = sd * s0 + cd * c0 * np.cos((ra - s_ra) * RAD) > cosR
            x = (cosR - sd * s0) / np.maximum(cd * c0, 1e-12); P = np.arccos(np.clip(x, -1, 1)) / np.pi
        else: inc, P = cone_and_mu(SRA[tgt], SDEC[tgt])
        if kind == "steady":
            n_ = int(inc.sum()); return float(poisson.sf(n_ - 1, P.sum()))
        if kind == "line":
            j = int(np.argmin(np.abs(EST - line))); w = np.abs(logE - EST[j]) <= 0.15
            return float(poisson.sf(int((inc & w).sum()) - 1, P[w].sum()))
        if kind == "clock":
            B = FL.phases(mjd[inc] - 55197.0, False); return float(rayleigh(np.asarray(B["carr"], float))[3])
        if kind == "burst":
            t = np.sort(mjd[inc]); nn = len(t); cP = np.concatenate([[0], np.cumsum(P[ORD])])
            j1 = np.searchsorted(t, t + 10.0, side="right"); k = j1 - np.arange(nn)
            muL = cP[np.searchsorted(MJDS, t + 10.0, side="right")] - cP[np.searchsorted(MJDS, t, side="left")]
            pl = poisson.sf(k - 2, np.maximum(muL, 1e-300)); pl[k < 2] = 1.0; return min(1.0, nn * float(pl.min()))
    finally:
        ra, dec, mjd, logE, aerr = base; R = np.maximum(1.5 * aerr, 0.5) * RAD; sd, cd = np.sin(dec * RAD), np.cos(dec * RAD); cosR = np.cos(R)
        ORD = np.argsort(mjd); MJDS = mjd[ORD]
def aeff_events_per_flux(dec_s):                                                        # E^-2 flux phi0 (GeV^-1 cm^-2 s^-1 at 1 GeV)
    tot = 0.0
    for f in sorted(glob.glob(f"{D}/uptime/*_exp.tab")):
        up = rd(f); lt = (up[:, 1] - up[:, 0]).sum() * 86400.0; nm = os.path.basename(f).replace("_exp.tab", "")
        af = f"{D}/irfs/{nm}_effectiveArea.tab"
        if not os.path.exists(af): af = f"{D}/irfs/IC86_II_effectiveArea.tab"
        A = rd(af); m = (A[:, 2] <= dec_s) & (A[:, 3] > dec_s)
        e1, e2 = 10 ** A[m, 0], 10 ** A[m, 1]; tot += lt * np.sum(A[m, 4] * (1 / e1 - 1 / e2))   # int A E^-2 dE, A constant per bin
    return tot
stars = rng.choice(len(SRA), 5, replace=False); out = []
def limit(kind, tgt, line=None):
    for n in NS:
        ps = [evaluate(kind, tgt, n, line) for _ in range(5)]
        if all(p < THR for p in ps): return n, ps
    return None, ps
for s in stars:
    n1, _ = limit("steady", int(s)); nb, _ = limit("burst", int(s)); nl4, _ = limit("line", int(s), 4.0); nl5, _ = limit("line", int(s), 5.0)
    fl = (n1 / aeff_events_per_flux(SDEC[s])) if n1 else None
    out.append(f"  star {int(s):3d} (dec {SDEC[s]:+6.1f}, {1000 / T['parallax'][s]:.1f} pc): steady {n1} events (E^-2 phi0 {fl:.2e} GeV^-1 cm^-2 s^-1)"
               if fl else f"  star {int(s):3d}: steady not reached")
    out[-1] += f"; 10-day burst {nb}; line logE 4: {nl4}, logE 5: {nl5}"
ns1, _ = limit("steady", "sun"); nsc, _ = limit("clock", "sun"); nsl, _ = limit("line", "sun", 4.0)
out.append(f"  Sun: steady {ns1} events; clock-modulated (carr k=4, 100%) {nsc} events; line logE 4: {nsl} events (Sun cone holds ~270 background events)")
txt = "D12 registered injections (threshold 5.6e-7; 5 of 5 trials; numbers of injected events)\n" + "\n".join(out)
open(os.path.expanduser("~/d12/runs/D12_injections.txt"), "w").write(txt + "\n"); print(txt)
