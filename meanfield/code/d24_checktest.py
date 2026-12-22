# exercise checks (a) and (b) before sealing: a 4 uT line injected into a surrogate must pass both (surrogates only)
import numpy as np, sys
sys.argv = ["x", "test"]
from d24_lib import *
j0, x = load(); n = len(x); y, ok = detrend(x); f = grid(n); FAM = families(f, n); H = n // 2
def half_stat(yy, fj):
    r = []
    for seg in (yy[:H], yy[H:]):
        m = len(seg); fh = grid(m); z = zspec(seg, m); r.append(z[np.abs(fh - fj) <= 1.0 / m].max())
    return r
rng = np.random.default_rng([24, 6]); fi = np.flatnonzero(FAM["candidate"]); t = np.arange(n); res = []
for amp in (3.0, 4.0, 6.0):
    hit = 0
    for _ in range(30):
        j = rng.choice(fi); yi, _ = detrend(x + amp * np.sin(2 * np.pi * f[j] * t + rng.uniform(0, 6.283))); yn = y * surrogate(y, rng) + (yi - y)
        h1, h2 = half_stat(yn, f[j]); hs = np.array([half_stat(y * surrogate(y, rng), f[j]) for _ in range(60)])
        hit += h1 > np.percentile(hs[:, 0], 95) and h2 > np.percentile(hs[:, 1], 95)
    print("check (a) on an injected line of %.0f uT (30 draws, 60 surrogates each): holds in %.0f%%" % (amp, 100 * hit / 30))
zw = zspec(ok.astype(float) - ok.mean(), n); m = FAM["candidate"]
print("check (b): statistic of the observed/missing pattern over candidate frequencies: fraction at or above 9.2 = %.4f (these frequencies could not yield a candidate); maximum %.1f at %.3f d" % (np.mean(zw[m] >= 9.2), zw[m].max(), 1 / f[np.flatnonzero(m)[np.argmax(zw[m])]]))
