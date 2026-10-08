"""How close does the nearest wrong-clock harmonic lie to each true-clock harmonic, in resolution elements (1/span)?
HMI 2014 cells (1 yr, 8 clocks incl. local, k 32-300) vs the AIA 16-yr disc (6 clocks, k 8-512)."""
import sys, os, math, numpy as np
sys.path.insert(0, os.path.expanduser("~/radio")); import clocks_true as CT
rng = np.random.default_rng(11); SC = 1 + rng.choice([-1, 1], 40) * rng.uniform(0.015, 0.025, 40)
def lat_of(i): return -55.0 + 10.0 * i
def rates(lat):
    s2 = math.sin(math.radians(lat))**2
    R = dict(CT.RATE); R["local"] = (14.713 - 2.396 * s2 - 1.787 * s2 * s2 - 0.9856) / 360.0; R["localS"] = CT.w_local(lat) / 360.0
    return R
def nearest(R, clocks, ks, span):
    fw = np.sort(np.concatenate([ks[None, :] * R[c] * SC[:, None] for c in clocks], axis=None)); out = []
    for c in clocks:
        f = ks * R[c]; i = np.searchsorted(fw, f)
        d = np.minimum(np.abs(f - fw[np.clip(i - 1, 0, len(fw) - 1)]), np.abs(fw[np.clip(i, 0, len(fw) - 1)] - f)); out.append(d * span)
    return np.concatenate(out)
for name, R, clocks, ks, span in (
        ("HMI 2014 cells, lat +5", rates(5), ["carr", "eq", "core", "local", "carrS", "eqS", "coreS", "localS"], np.arange(32, 301), 364.0),
        ("AIA 16-yr disc", dict(CT.RATE), ["carr", "eq", "core", "carrS", "eqS", "coreS"], np.arange(8, 513), 5711.0),
        ("NoRP 32-yr", dict(CT.RATE), ["carr", "eq", "core", "carrS", "eqS", "coreS"], np.arange(82, 512), 11750.0)):
    d = nearest(R, clocks, ks, span)
    print(f"{name:24s}: nearest wrong-clock harmonic, median {np.median(d):.3f} res; within 0.05 res {100*np.mean(d<0.05):5.1f}%; "
          f"within 0.1 {100*np.mean(d<0.1):5.1f}%; within 0.25 {100*np.mean(d<0.25):5.1f}%")
