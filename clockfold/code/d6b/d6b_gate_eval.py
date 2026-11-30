"""d6b_gate_eval.py G1|G2|G3|G4 -- D6b_PREREG gates (cells only; dry seeds 201..250).
G1 (seed 201): null check 0.5-2% below 0.01; <= 1 of 40 wrong clocks or the registered empirical rule. G2: rank KS p > 0.01 and the
dry true clock below max-T in <= 3 of 50. G3: registered fraction below 1e-3 <= 3x the dry mean (aggregate counts only).
G4: per-year equatorial rotation (corrected cells, from the seed-201 run) within 1% of pooled and within 0.3% of D6's own per year."""
import sys, glob, re, numpy as np
from scipy.stats import kstest
g = sys.argv[1]
if g == "G1":
    z = np.load("runs/dry_s201_cells.npz"); P = z["P"]; nc = 100 * np.mean(P < 0.01); f = int(z["fires"]); ok = 0.5 <= nc <= 2.0
    print(f"G1 cells: null check {nc:.3f}% (0.5-2), p<1e-3 {100*np.mean(P<1e-3):.4f}%, wrong clocks firing {f}/40{' (empirical rule applies)' if f > 1 else ''} -> {'PASSED' if ok else 'FAILED'}")
elif g == "G2":
    fs = sorted(glob.glob("runs/dry_s2[0-9][0-9]_cells.npz")); R = []; below = 0
    for f_ in fs:
        z = np.load(f_); R.append((int(z["rank"]) + 0.5) / len(z["mT"])); below += float(z["truemin"]) < float(z["THR_MT"])
    ks = kstest(R, "uniform").pvalue; ok = ks > 0.01 and below <= 3 and len(fs) == 50
    print(f"G2 cells: {len(fs)} realisations; rank KS p {ks:.3f} (> 0.01); dry true clock below max-T in {below}/{len(fs)} (<= 3) -> {'PASSED' if ok else 'FAILED'}; quartiles {np.percentile(R, [25, 50, 75]).round(3).tolist()}")
elif g == "G3":
    fs = sorted(glob.glob("runs/dry_s2[0-9][0-9]_cells.npz")); d3 = np.mean([np.mean(np.load(f)["P"] < 1e-3) for f in fs]); d2 = np.mean([np.mean(np.load(f)["P"] < 1e-2) for f in fs])
    P = np.load("runs/reg_cells.npz")["P"]; r = np.mean(P < 1e-3); ok = r <= 3 * d3
    print(f"G3 cells: {len(P)} counted tests; below 1e-3: registered {100*r:.4f}% vs dry mean {100*d3:.4f}% over {len(fs)} runs (ratio {r/d3:.2f}, limit 3) -> {'PASSED' if ok else 'FAILED: not informative'}; below 0.01: {100*np.mean(P < 0.01):.3f}% vs dry {100*d2:.3f}%")
else:
    def years(path):
        txt = open(path).read(); return {int(y): float(v) for y, v in re.findall(r"^\s+(20\d\d): \+?([\d.]+) km/s", txt, re.M)}, float(re.search(r"pooled \+?([\d.]+) km/s", txt).group(1))
    a, pa = years("runs/dry_s201_cells.txt"); b, pb = years("/home/dxtra/d6/runs/dry_s01_cells.txt"); ok = True
    for y in sorted(a):
        d1 = 100 * (a[y] / pa - 1); d2 = 100 * (a[y] / b[y] - 1); ok &= abs(d1) <= 1 and abs(d2) <= 0.3
        print(f"  {y}: {a[y]:.4f} km/s ({d1:+.2f}% of pooled; {d2:+.3f}% vs D6 {b[y]:.4f})")
    print(f"G4 cells: pooled {pa:.4f} (D6 {pb:.4f}) -> {'PASSED' if ok else 'FAILED'}")
sys.exit(0 if ok else 1)
