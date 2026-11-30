"""d17_grey.py -- B2 GREY TEST (D17_PREREG): at the TSI candidate fundamentals, each channel's p on its OWN frequency grid
(the saved f0 is the last series' grid; each series has its own record length T). Also the TSI line's fractional amplitude
and the SPM upper limits at the same frequency, from each channel's normalised periodogram."""
import os, sys, importlib.util, numpy as np
os.chdir(os.path.expanduser("~/d17")); sys.argv = ["d17b2.py", "/dev/null"]
spec = importlib.util.spec_from_file_location("b2", "d17b2.py"); b2 = importlib.util.module_from_spec(spec); spec.loader.exec_module(b2)
T = np.load("runs/b2_true.npz"); grids = {}
for q in b2.SER:
    i, n, ys = b2.grid(b2.b1.series(q)); Tq = n * b2.DT; i_lo = int(np.ceil(Tq / 3.5)); i_hi = int(np.floor(72.0 * Tq))
    grids[q] = np.arange(i_lo, i_hi + 1) / Tq
jt = int(np.argmin(T["TSI_K8_p"])); fpk = grids["TSI"][jt]
print(f"TSI K8 minimum p {float(T['TSI_K8_p'][jt]):.2e} at {fpk:.5f} c/d ({24/fpk:.4f} h)")
for fc in (fpk, fpk / 2, fpk / 6):
    row = []
    for q in b2.SER:
        j = int(np.argmin(np.abs(grids[q] - fc)))
        row.append(f"{q} " + " ".join("K%d:%.1e" % (K, float(T['%s_K%d_p' % (q, K)][j])) for K in (8, 16, 32)) + f" (f {grids[q][j]:.5f})")
    print(f"at {fc:.5f} c/d: " + " | ".join(row))
