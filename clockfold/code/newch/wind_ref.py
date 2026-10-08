import numpy as np, pandas as pd, math
from scipy.stats import norm
Z = np.load("ser_waves_a4.npz"); T = Z["t"]; R = Z["R"]; names = list(Z["names"]); f0 = 225 * 14.713 / 360
print(f"Wind/WAVES reference for the STEREO follow-up: f0 = eqS k=225 = {f0:.6f} c/d; phase = arg <y exp(-2 pi i f0 t)>, t in days since 2010-01-01 UTC")
def series(q, ver):
    x = R[:, q].astype(float); g = np.isfinite(x); t = T[g]; v = x[g] * np.log(10)
    if ver == "rank":
        w = np.floor(t / 27).astype(int); y = np.empty_like(v)
        for k in np.unique(w):
            s = w == k; r = np.argsort(np.argsort(v[s])); y[s] = norm.ppf((r + 0.5) / s.sum())
        v = y
    y = v - pd.Series(v, index=pd.to_datetime(t, unit="D")).rolling("1D", center=True, min_periods=10).median().to_numpy(); ok = np.isfinite(y)
    t, y = t[ok], y[ok]
    if ver == "ln":
        w = np.floor(t / 27).astype(int); keep = np.ones(len(y), bool)
        for k in np.unique(w):
            s = w == k; sg = 1.4826 * np.median(np.abs(y[s] - np.median(y[s]))); keep[s] = np.abs(y[s]) <= 5 * sg
        t, y = t[keep], y[keep]
    return t, y
UNITS = {"rank": "normal-score", "ln": "ln power"}
for nm in ("RAD2 5305-7300 kHz (40 ch)", "RAD2 7300-10046 kHz (55 ch)", "RAD2 10046-13825 kHz (76 ch)"):
    q = names.index(nm)
    for ver in ("rank", "ln"):
        t, y = series(q, ver)
        for lab, m in (("1995-2021", np.ones(len(t), bool)), ("2007-2021", t >= -1096)):
            z = 2 * np.mean(y[m] * np.exp(-2j * np.pi * f0 * t[m])); s = np.std(y[m]) * math.sqrt(2 / m.sum())
            print(f"  {nm:30s} {ver:4s} {lab}: amplitude {abs(z):.3e} +- {s:.1e} ({UNITS[ver]}), |z|/sigma {abs(z)/s:5.1f}, phase {np.angle(z)/(2*np.pi):+.3f} cyc +- {s/abs(z)/(2*np.pi):.3f}")
