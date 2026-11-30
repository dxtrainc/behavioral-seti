"""d6c_gate_eval.py G1|G2|G3 -- D6c_PREREG gates (cells; dry seeds 301..350). Exit 1 on failure (stops the Slurm chain)."""
import sys, glob, numpy as np
from scipy.stats import kstest
g = sys.argv[1]; L = open("/home/dxtra/d6c/d6c.log", "a")
if g == "G1":
    z = np.load("runs/dry_s301_cells.npz"); P = z["P"]; nc = 100 * np.mean(P < 0.01); f = int(z["fires"]); ok = 0.5 <= nc <= 2.0
    msg = f"G1 cells: null check {nc:.3f}% (0.5-2), p<1e-3 {100*np.mean(P<1e-3):.4f}%, wrong clocks firing {f}/40{' (empirical rule applies)' if f > 1 else ''} -> {'PASSED' if ok else 'FAILED'}"
elif g == "G2":
    fs = sorted(glob.glob("runs/dry_s3[0-9][0-9]_cells.npz")); R = []; below = 0
    for f_ in fs:
        z = np.load(f_); R.append((int(z["rank"]) + 0.5) / len(z["mT"])); below += float(z["truemin"]) < float(z["THR_MT"])
    ks = kstest(R, "uniform").pvalue; ok = ks > 0.01 and below <= 3 and len(fs) == 50
    msg = f"G2 cells: {len(fs)} realisations; rank KS p {ks:.3f} (> 0.01); dry true clock below max-T in {below}/{len(fs)} (<= 3) -> {'PASSED' if ok else 'FAILED'}; quartiles {np.percentile(R, [25, 50, 75]).round(3).tolist()}"
else:
    fs = sorted(glob.glob("runs/dry_s3[0-9][0-9]_cells.npz")); d3 = np.mean([np.mean(np.load(f)["P"] < 1e-3) for f in fs]); d2 = np.mean([np.mean(np.load(f)["P"] < 1e-2) for f in fs])
    P = np.load("runs/reg_cells.npz")["P"]; r = np.mean(P < 1e-3); ok = r <= 3 * d3
    msg = f"G3 cells: {len(P)} counted tests; below 1e-3: registered {100*r:.4f}% vs dry mean {100*d3:.4f}% over {len(fs)} runs (ratio {r/d3:.2f}, limit 3) -> {'PASSED' if ok else 'FAILED: not informative'}; below 0.01: {100*np.mean(P < 0.01):.3f}% vs dry {100*d2:.3f}%"
print(msg); L.write(__import__("time").strftime("%F %T ") + msg + "\n"); sys.exit(0 if ok else 1)
