#!/usr/bin/env python3
"""D12 analysis (D12_PREREG.txt + Amendment 1). One realisation: SCR = 0 is the registered (real) run; SCR = 1..20 are the
scrambled realisations (event RA redrawn uniformly; event times permuted within each season file). Background expectations
are computed EXACTLY by averaging each event over right ascension (the registered declination-band scaling without its
approximations; NOTE 1). Writes OUT.pkl with every counted test (T1 steady, T2 burst, T3 Sun on the solar clocks, T4 line,
T5 alerts) and the T3 controls (fake Suns, 40 wrong-rate clocks). Usage: d12_run.py SCR OUT.pkl"""
import os, sys, glob, json, io, pickle, numpy as np
from scipy.stats import poisson
sys.path.insert(0, os.path.expanduser("~/d8")); import d8_foldlib as FL
SCR, OUT = int(sys.argv[1]), sys.argv[2]; D = os.path.expanduser("~/d12/data"); RAD = np.pi / 180
def rd(path): return np.loadtxt(io.StringIO(open(path).read().replace('"', "")), comments="#", ndmin=2)
EV, SEAS, UP = [], [], []
for i, f in enumerate(sorted(glob.glob(f"{D}/events/*_exp.tab"))):
    a = rd(f); EV.append(a); SEAS.append(np.full(len(a), i)); UP.append(rd(f.replace("/events/", "/uptime/")))
EV = np.vstack(EV); SEAS = np.concatenate(SEAS); UP = np.vstack(UP); UP = UP[np.argsort(UP[:, 0])]
mjd, logE, aerr, ra, dec = EV[:, 0].copy(), EV[:, 1], EV[:, 2], EV[:, 3].copy(), EV[:, 4]
rng = np.random.default_rng(20261015 + 1000 * SCR)
if SCR:
    ra = rng.uniform(0, 360, len(ra))
    for s in np.unique(SEAS):
        m = np.flatnonzero(SEAS == s); mjd[m] = mjd[m][rng.permutation(len(m))]
R = np.maximum(1.5 * aerr, 0.5) * RAD                                                   # each event's cone radius
cumLT = np.concatenate([[0], np.cumsum(UP[:, 1] - UP[:, 0])]); LT_TOT = cumLT[-1]
def LT(t):                                                                              # livetime up to time t
    i = np.searchsorted(UP[:, 0], t, side="right") - 1; i = np.clip(i, 0, len(UP) - 1)
    return cumLT[i] + np.clip(t - UP[i, 0], 0, UP[i, 1] - UP[i, 0])
sd, cd = np.sin(dec * RAD), np.cos(dec * RAD); cosR = np.cos(R)
def cone_and_mu(ra_s, dec_s, ra_e=None, dec_e_sd=None):
    """in-cone mask (events within their own R of the target) and each event's RA-averaged probability of being in it"""
    re_ = ra if ra_e is None else ra_e
    s0, c0 = np.sin(dec_s * RAD), np.cos(dec_s * RAD)
    cdist = sd * s0 + cd * c0 * np.cos((re_ - ra_s) * RAD); inc = cdist > cosR
    x = (cosR - sd * s0) / np.maximum(cd * c0, 1e-12); P = np.arccos(np.clip(x, -1, 1)) / np.pi
    return inc, P
T = json.load(open(os.path.expanduser("~/d12/d12_targets.json"))); SRA, SDEC = np.array(T["ra2013"]), np.array(T["dec2013"])
EST = np.round(np.arange(2.0, 7.0001, 0.1), 1)
def line_tests(inc, P):
    out = []
    for x in EST:
        w = np.abs(logE - x) <= 0.15; mu = P[w].sum(); n = int((inc & w).sum()); out.append(float(poisson.sf(n - 1, mu)) if n else 1.0)
    return out
ORD = np.argsort(mjd); MJDS = mjd[ORD]
res = dict(scr=SCR, T1=[], T2=[], T4=[], T2check=None)
stackN = np.zeros(len(EST), int); stackMU = np.zeros(len(EST))
for i in range(len(SRA)):
    inc, P = cone_and_mu(SRA[i], SDEC[i]); mu = P.sum(); n = int(inc.sum())
    res["T1"].append(float(poisson.sf(n - 1, mu)) if n else 1.0)
    t = np.sort(mjd[inc])
    cP = np.concatenate([[0], np.cumsum(P[ORD])])                                       # Amendment 2: expected in-cone count in a
    for L in (1.0, 10.0, 100.0, 1000.0):                                                # window = RA-averaged sum over the events
        best = 1.0                                                                      # actually recorded in it (season rates kept)
        if n >= 2:
            j1 = np.searchsorted(t, t + L, side="right"); k = j1 - np.arange(n)
            muL = cP[np.searchsorted(MJDS, t + L, side="right")] - cP[np.searchsorted(MJDS, t, side="left")]
            pl = poisson.sf(k - 2, np.maximum(muL, 1e-300)); pl[k < 2] = 1.0           # window opens AT an event: P(>= k-1 others)
            best = min(1.0, n * float(pl.min()))
        res["T2"].append(best)
    res["T4"].append(line_tests(inc, P))
    for j, x in enumerate(EST):
        w = np.abs(logE - x) <= 0.15; stackN[j] += int((inc & w).sum()); stackMU[j] += P[w].sum()
res["T4stack"] = [float(poisson.sf(n - 1, m)) if n else 1.0 for n, m in zip(stackN, stackMU)]
# --- the Sun: apparent position at each event time (low-precision ephemeris, ~0.01 deg; Astronomical Almanac)
def sun_radec(mjd_):
    n = mjd_ - 51544.5; L = (280.460 + 0.9856474 * n) % 360; g = np.radians((357.528 + 0.9856003 * n) % 360)
    lam = np.radians(L + 1.915 * np.sin(g) + 0.020 * np.sin(2 * g)); eps = np.radians(23.439 - 4.0e-7 * n)
    return np.degrees(np.arctan2(np.cos(eps) * np.sin(lam), np.cos(lam))) % 360, np.degrees(np.arcsin(np.sin(eps) * np.sin(lam)))
sra, sdec = sun_radec(mjd)
def sun_cone(off):
    s0, c0 = np.sin(sdec * RAD), np.cos(sdec * RAD)
    cdist = sd * s0 + cd * c0 * np.cos((ra - (sra + off)) * RAD); inc = cdist > cosR
    x = (cosR - sd * s0) / np.maximum(cd * c0, 1e-12); P = np.arccos(np.clip(x, -1, 1)) / np.pi
    return inc, P
inc_s, P_s = sun_cone(0.0)
res["T4sun"] = line_tests(inc_s, P_s); res["sun_n"] = int(inc_s.sum()); res["sun_mu"] = float(P_s.sum())
tday = mjd - 55197.0                                                                    # days since 2010-01-01 (clock module time)
CL = list(FL.RATE.keys()); KS = np.arange(1, 65)
def rayleigh(ph):
    N = len(ph)
    if N < 5: return np.ones(len(KS))
    a = 2 * np.pi * KS[:, None] * ph[None, :]; Z = 2.0 / N * (np.cos(a).sum(1) ** 2 + np.sin(a).sum(1) ** 2)
    return np.exp(-Z / 2)
def fold_set(inc):
    B = FL.phases(tday[inc], False); return {c: rayleigh(np.asarray(B[c], float)) for c in CL}, B
F0, B0 = fold_set(inc_s); res["T3"] = {c: F0[c].tolist() for c in CL}
res["T3fake"] = {}
for m in range(1, 8):
    incf, _ = sun_cone(45.0 * m); Ff, _ = fold_set(incf); res["T3fake"][45 * m] = {c: Ff[c].tolist() for c in CL}
U = np.random.default_rng(777).uniform(0.015, 0.025, 40) * np.where(np.arange(40) % 2, 1, -1)
res["T3wrong"] = [{c: rayleigh(np.asarray(B0[c], float) * (1 + u)).tolist() for c in CL} for u in U]
# --- T5 alerts (IceCat-1 up to 2020-12-31; analytic Poisson, Amendment 1)
import csv
A = [r for r in csv.DictReader(open(f"{D}/icecat_IceCube_Gold_Bronze_Tracks.tab"), delimiter="\t") if float(r["EVENTMJD"]) < 59215.0]
arng = np.random.default_rng(99 + SCR); nco = 0; muco = 0.0
for r in A:
    ar = float(r["RA"]) if not SCR else arng.uniform(0, 360); ad = float(r["DEC"])
    rp, rm, dp, dm = (abs(float(r[k])) for k in ("RA_ERR_PLUS", "RA_ERR_MINUS", "DEC_ERR_PLUS", "DEC_ERR_MINUS"))
    dra = ((SRA - ar + 180) % 360) - 180; ddec = SDEC - ad
    inside = (dra / np.where(dra >= 0, rp, rm)) ** 2 + (ddec / np.where(ddec >= 0, dp, dm)) ** 2 <= 1
    nco += int(inside.sum())
    band = np.abs(SDEC - ad) <= 10; area = 360 * (np.sin(np.radians(min(ad + 10, 90))) - np.sin(np.radians(max(ad - 10, -90)))) / np.radians(1)
    muco += band.sum() / max(area, 1e-9) * np.pi * 0.25 * (rp + rm) * (dp + dm) * np.cos(np.radians(ad))
res["T5"] = float(poisson.sf(nco - 1, muco)) if nco else 1.0; res["T5_n"] = nco; res["T5_mu"] = muco; res["T5_alerts"] = len(A)
counted = res["T1"] + res["T2"] + [p for r in res["T4"] for p in r] + res["T4stack"] + res["T4sun"] + [p for c in CL for p in res["T3"][c]] + [res["T5"]]
res["counted"] = np.array(counted); res["ntests"] = len(counted); res["pmin"] = float(np.min(counted))
pickle.dump(res, open(OUT, "wb"))
print(f"SCR {SCR}: tests {len(counted)}; p<0.01 {np.mean(res['counted'] < 0.01) * 100:.2f}%; p<1e-3 {np.mean(res['counted'] < 1e-3) * 100:.3f}%; min p {res['pmin']:.2e}; "
      f"Sun cone {res['sun_n']} events (mu {res['sun_mu']:.1f}); alerts {len(A)}, coincidences {nco} (mu {muco:.2f})")
