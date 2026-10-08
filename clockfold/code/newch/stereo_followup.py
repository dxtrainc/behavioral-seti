#!/usr/bin/env python3
"""STEREO/WAVES follow-up of the Test 20 leading line (prereg/FOLLOWUP_STEREO_WAVES_PREREG.txt + ACQUISITION record).
Single pre-specified frequency f0 = 9.195625 c/d. S/WAVES HFR one-minute files: line 1 = 319 frequencies (kHz), line 2 =
the day's background (dB), then rows 'minute value[319]' with value = dB above that background; value == -background
marks no data. Level = background + value (dB) -> ln power = dB ln(10)/10.
Bands 5305-7300, 7300-10046, 10046-13825 kHz: median over channels finite in >= 50% of minutes. Minute-of-day mask: any
minute whose mean departs by > 20 x MAD in any band, widened +-4 min. Versions: rank (normal scores per 27-d window, 1-d
running median removed; PRIMARY) and ln (1-d running median removed, 5-sigma clip per 27 d), as the Wind reference.
Light time: t_c = t - (r_STEREO - r_Wind) AU/c, r_Wind = 0.99 r_Earth. Statistic per band: z = 2 <y exp(-2 pi i f0 t_c)>;
power ratio to decoys at f0 + j/span, 5 <= |j| <= 60; p = (1 + r/n)^-n; bands combined by Fisher. Phase compared with
Wind over 2007-2021; amplitude (ln) compared with Wind. Injections: sine at f0 with Wind's ln amplitude per band, into
the RAW ln band series before any cleaning, 5 random phases, recovered = combined p < 1e-3.
Usage: stereo_followup.py A|B OUT.txt"""
import sys, os, glob, math, numpy as np, pandas as pd
from multiprocessing import Pool
from scipy.stats import norm, chi2
from astropy.time import Time
from astropy.coordinates import get_body_barycentric, solar_system_ephemeris
import astropy.units as u
SC, OUT = sys.argv[1], sys.argv[2]; D = os.path.expanduser(f"~/newch/stereo_{SC.lower()}_hfr")
F0 = 225 * 14.713 / 360; BANDS = [(5305, 7300), (7300, 10046), (10046, 13825)]
WIND = {"phase": [0.289, 0.301, 0.308], "phase_err": [0.011, 0.009, 0.007], "amp_ln": [2.492e-5, 3.503e-5, 4.544e-5]}
J = np.r_[-60:-4, 5:61]
def read(f):
    L = open(f).read().split("\n"); fr = np.array(L[0].split(), float); bg = np.array(L[1].split(), float)
    rows = np.array([r.split() for r in L[2:] if r.strip()], float)
    if rows.ndim != 2 or rows.shape[1] != len(fr) + 1: return None
    v = rows[:, 1:]; lev = bg[None, :] + v; lev[np.isclose(v, -bg[None, :], atol=1e-3)] = np.nan
    d = os.path.basename(f).split("_")[-2]; day0 = (np.datetime64(f"{d[:4]}-{d[4:6]}-{d[6:]}") - np.datetime64("2010-01-01")).astype(int)
    return fr, day0 + rows[:, 0] / 1440.0, (lev * math.log(10) / 10).astype(np.float32)
def runmed(t, x, W="1D"): return pd.Series(x, index=pd.to_datetime(t, unit="D", origin="2010-01-01")).rolling(W, center=True, min_periods=10).median().to_numpy()
def windows(t):
    w = np.floor(t / 27).astype(np.int64); o = np.argsort(w, kind="stable"); u_, st = np.unique(w[o], return_index=True)
    return [o[a:b] for a, b in zip(st, list(st[1:]) + [len(o)])]
def clean(t, x, ver):
    g = np.isfinite(x); t, v = t[g], x[g].astype(float)
    if ver == "rank":
        y = np.empty_like(v)
        for w in windows(t): r = np.argsort(np.argsort(v[w], kind="stable"), kind="stable"); y[w] = norm.ppf((r + 0.5) / len(w))
        v = y
    y = v - runmed(t, v); ok = np.isfinite(y); t, y = t[ok], y[ok]
    if ver == "ln":
        keep = np.ones(len(y), bool)
        for w in windows(t): s = 1.4826 * np.median(np.abs(y[w] - np.median(y[w]))); keep[w] = np.abs(y[w]) <= 5 * max(s, 1e-12)
        t, y = t[keep], y[keep]
    return t, y
def zsum(t, y, f):
    out = 0j
    for a in range(0, len(t), 2_000_000): out += np.sum(y[a:a + 2_000_000] * np.exp(-2j * np.pi * f * t[a:a + 2_000_000]))
    return 2 * out / len(t)
def stat(t, y):
    span = t[-1] - t[0]; z0 = zsum(t, y, F0); P = np.array([abs(zsum(t, y, F0 + j / span))**2 for j in J])
    r = abs(z0)**2 / P.mean(); n = len(J); return z0, r, (1 + r / n) ** (-n), np.std(y) * math.sqrt(2 / len(y))
if __name__ == "__main__":
    log = open(OUT, "w")
    def say(s): print(s, flush=True); log.write(s + "\n"); log.flush()
    fs = sorted(glob.glob(f"{D}/*.txt"))
    with Pool(16) as p: R = [r for r in p.map(read, fs, chunksize=8) if r is not None]
    fr = R[0][0]; T = np.concatenate([r[1] for r in R]); X = np.concatenate([r[2] for r in R]); o = np.argsort(T, kind="stable"); T, X = T[o], X[o]
    good = np.isfinite(X).mean(0) >= 0.5
    B = np.stack([np.nanmedian(np.where(good[None, (fr >= a) & (fr < b)], X[:, (fr >= a) & (fr < b)], np.nan), 1) for a, b in BANDS], 1); del X
    mod = np.round((T % 1) * 1440).astype(int) % 1440; bad = np.zeros(1440, bool)
    for k in range(3):
        g = np.isfinite(B[:, k]); s = np.bincount(mod[g], B[g, k], 1440) / np.maximum(np.bincount(mod[g], minlength=1440), 1); s -= np.median(s)
        bad |= np.abs(s) > 20 * np.median(np.abs(s))
    badw = np.convolve(bad.astype(int), np.ones(9, int), "same") > 0; B[badw[mod]] = np.nan
    say(f"STEREO-{SC}: {len(R)} days, {len(T)} minutes ({T[0]:.1f}..{T[-1]:.1f} d since 2010); channels per band {[int((good & (fr >= a) & (fr < b)).sum()) for a, b in BANDS]}; "
        f"masked minutes of day: {np.flatnonzero(bad).tolist()} (+-4); finite per band {np.isfinite(B).mean(0).round(3).tolist()}")
    Z = np.load(os.path.expanduser("~/newch/stereo_r.npz")); rS = np.interp(T, Z[f"t{SC}"], Z[f"r{SC}"])
    tg = np.arange(np.floor(T[0]), np.ceil(T[-1]) + 1, 1.0)
    with solar_system_ephemeris.set("builtin"):
        tm = Time("2010-01-01", scale="utc") + tg * u.day; rE = np.linalg.norm((get_body_barycentric("earth", tm) - get_body_barycentric("sun", tm)).xyz.to(u.AU).value, axis=0)
    dt = (rS - 0.99 * np.interp(T, tg, rE)) * 499.004784 / 86400.0; TC = T - dt
    say(f"light-time correction: {dt.min()*86400:+.1f} .. {dt.max()*86400:+.1f} s  (= {dt.min()*F0:+.4f} .. {dt.max()*F0:+.4f} cycles)")
    res = {}
    for ver in ("rank", "ln"):
        for k, (a, b) in enumerate(BANDS):
            t, y = clean(TC, B[:, k], ver); z, r, p, s = stat(t, y); m = t <= 4352.0
            zo = 2 * np.mean(y[m] * np.exp(-2j * np.pi * F0 * t[m])); so = np.std(y[m]) * math.sqrt(2 / m.sum())
            res[(ver, k)] = (z, r, p, s, zo, so)
            say(f"  {ver:4s} {a}-{b} kHz: full span ratio {r:6.2f} p {p:.2e}, amplitude {abs(z):.3e} +- {s:.1e}, phase {np.angle(z)/(2*np.pi):+.3f}; "
                f"overlap with Wind (to 2021-11): amplitude {abs(zo):.3e}, phase {np.angle(zo)/(2*np.pi):+.3f} +- {so/max(abs(zo),1e-30)/(2*np.pi):.3f}"
                + (f"   [Wind: phase {WIND['phase'][k]:+.3f}{', ln amp %.2e' % WIND['amp_ln'][k] if ver == 'ln' else ''}]"))
    pc = chi2.sf(-2 * sum(math.log(max(res[("rank", k)][2], 1e-300)) for k in range(3)), 6)
    w = np.array([1 / res[("rank", k)][5]**2 for k in range(3)]); zc = sum(w[k] * res[("rank", k)][4] for k in range(3)) / w.sum()
    wph = np.angle(sum(np.exp(2j * np.pi * WIND["phase"][k]) / WIND["phase_err"][k]**2 for k in range(3))) / (2 * np.pi)
    dph = (np.angle(zc) / (2 * np.pi) - wph + 0.5) % 1 - 0.5
    amp_ratio = np.mean([abs(res[("ln", k)][4]) / WIND["amp_ln"][k] for k in range(3)])
    say(f"COMBINED (rank, Fisher): p = {pc:.2e}; overlap phase {np.angle(zc)/(2*np.pi):+.3f} vs Wind {wph:+.3f} -> difference {dph:+.3f} cycles; "
        f"ln amplitude / Wind = {amp_ratio:.2f}")
    # injections at Wind's ln amplitude, into the RAW ln band series before any cleaning
    rng = np.random.default_rng(29); hits = 0; pl = []
    for trial in range(5):
        ps = []
        for k in range(3):
            xi = B[:, k] + WIND["amp_ln"][k] * np.sin(2 * np.pi * F0 * TC + rng.uniform(0, 2 * np.pi))
            t, y = clean(TC, xi, "rank"); ps.append(stat(t, y)[2])
        pci = chi2.sf(-2 * sum(math.log(max(q, 1e-300)) for q in ps), 6); pl.append(pci); hits += pci < 1e-3
    say(f"INJECTIONS at Wind's ln amplitude (sine, raw series, 5 phases): combined p {', '.join(f'{q:.1e}' for q in pl)} -> recovered {hits}/5 at p < 1e-3")
    if pc < 1e-3 and abs(dph) <= 0.05 and 1 / 3 <= amp_ratio <= 3: v = "CONFIRMED as a whole-Sun modulation (registered criteria)"
    elif pc > 0.01 and hits >= 4: v = "REJECTED: the Wind line is instrumental (registered criteria)"
    else: v = "INCONCLUSIVE under the registered criteria"
    say(f"OUTCOME (STEREO-{SC}): {v}")
