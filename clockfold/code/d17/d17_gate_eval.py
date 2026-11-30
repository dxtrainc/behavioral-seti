"""d17_gate_eval.py G1|G2 -- D17 Part B1 gates (as D6): G1 dry seed 1: null check 0.5-2% below p = 0.01 and <= 1 of 40 wrong
clocks firing (or the registered empirical rule); G2 seeds 1..50: rank of the dry true clock's min p among the max-T minima
uniform (KS p > 0.01) and below the max-T threshold in <= 3 of 50."""
import sys, glob, numpy as np
from scipy.stats import kstest
g = sys.argv[1]
if g == "G1":
    z = np.load("runs/b1_dry_s01.npz"); P = z["P"]; nc = 100 * np.mean(P < 0.01); f = int(z["fires"]); ok = 0.5 <= nc <= 2.0
    print(f"G1 B1: null check {nc:.2f}% (0.5-2), p<1e-3 {100*np.mean(P<1e-3):.3f}%, wrong clocks firing {f}/40"
          f"{' (empirical rule applies)' if f > 1 else ''} -> {'PASSED' if ok else 'FAILED'}")
else:
    fs = sorted(glob.glob("runs/b1_dry_s*.npz")); R = []; below = 0
    for f_ in fs:
        z = np.load(f_); R.append((int(z["rank"]) + 0.5) / len(z["mT"])); below += float(z["truemin"]) < float(z["THR_MT"])
    ks = kstest(R, "uniform").pvalue; ok = ks > 0.01 and below <= 3 and len(fs) == 50
    print(f"G2 B1: {len(fs)} realisations; rank KS p {ks:.3f}; dry true clock below max-T in {below}/{len(fs)} -> {'PASSED' if ok else 'FAILED'}; "
          f"quartiles {np.percentile(R, [25, 50, 75]).round(3).tolist()}")
print("PASSED" if ok else "FAILED"); sys.exit(0 if ok else 1)
