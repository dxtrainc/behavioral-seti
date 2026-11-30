"""G0 failure debug 3 (post-hoc): the comb in the series EXACTLY as the D6 search prepares them (prep(): mu > 0.6, geometry
regression, time-based 1-d detrend), uncorrected (d6_cells) vs corrected (d6b_cells). Amplitude 2|mean(y e^{-2 pi i f t})|."""
import numpy as np, os, sys, importlib.util
os.environ["FOLD_KMAX"] = "300"
def mod(path, src):
    sys.argv = [path, src, "1", "/dev/null"]; sp = importlib.util.spec_from_file_location(os.path.basename(path)[:-3], path)
    m = importlib.util.module_from_spec(sp); sys.path.insert(0, os.path.dirname(path)); sp.loader.exec_module(m); return m
A = mod(os.path.expanduser("~/d6/d6_cells.py"), os.path.expanduser("~/d6/combhmiV_all.npz"))
B = mod(os.path.expanduser("~/d6b/d6b_cells.py"), os.path.expanduser("~/d6b/combhmiV_d6b.npz"))
FS = 1 / 27.2753; F = [1 + n * FS for n in range(-8, 9)] + [2 + n * FS for n in range(-4, 5)]
for i in (2, 3, 5, 7):
    ra, rb = np.zeros(len(F)), np.zeros(len(F)); n = 0
    for j in range(36):
        pa, pb = A.prep(i, j), B.prep(i, j)
        if pa is None or pb is None: continue
        n += 1
        for q, f in enumerate(F):
            ra[q] += 2 * abs(np.mean(pa[1] * np.exp(-2j * np.pi * f * A.t[pa[0]]))); rb[q] += 2 * abs(np.mean(pb[1] * np.exp(-2j * np.pi * f * B.t[pb[0]])))
    ra /= n; rb /= n
    print(f"lat {A.lat_of(i):+.0f} ({n} cells): " + "; ".join(f"{'1' if f < 1.6 else '2'}{round((f - (1 if f < 1.6 else 2)) / FS):+d}: {a:.1f}->{b:.1f}" for f, a, b in zip(F, ra, rb)), flush=True)
