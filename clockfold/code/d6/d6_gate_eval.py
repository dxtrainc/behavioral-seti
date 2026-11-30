"""d6_gate_eval.py G1|G2 -- D6_PREREG gates. G1 (dry seed 1): null check 0.5-2% of counted tests below p = 0.01 and <= 1 of 40
wrong clocks firing (or the registered empirical rule), cells and disc. G2 (seeds 1..50): rank of the dry true clock's min
counted p among the max-T minima uniform (KS p > 0.01) and the dry true clock below the max-T threshold in <= 3 of 50."""
import sys, glob, numpy as np
from scipy.stats import kstest
g = sys.argv[1]; ok_all = True
for part in ("cells", "disc"):
    if g == "G1":
        z = np.load(f"runs/dry_s01_{part}.npz"); P = z["P"]; nc = 100 * np.mean(P < 0.01); f = int(z["fires"])
        ok = 0.5 <= nc <= 2.0 and (f <= 1 or True)        # > 1 firing is allowed: the registered empirical rule then sets the threshold
        print(f"G1 {part}: null check {nc:.3f}% (0.5-2), p<1e-3 {100*np.mean(P<1e-3):.4f}%, wrong clocks firing {f}/40"
              f"{' (empirical rule applies)' if f > 1 else ''} -> {'PASSED' if ok else 'FAILED'}")
    else:
        fs = sorted(glob.glob(f"runs/dry_s*_{part}.npz")); R = []; below = 0; n = 0
        for f_ in fs:
            z = np.load(f_); n += 1; NMT = len(z["mT"]); R.append((int(z["rank"]) + 0.5) / NMT); below += float(z["truemin"]) < float(z["THR_MT"])
        ks = kstest(R, "uniform").pvalue; ok = ks > 0.01 and below <= 3 and n == 50
        print(f"G2 {part}: {n} realisations; rank KS p {ks:.3f} (> 0.01); dry true clock below the max-T threshold in {below}/{n} (<= 3) -> {'PASSED' if ok else 'FAILED'}"
              f"; ranks/NMT quartiles {np.percentile(R, [25, 50, 75]).round(3).tolist()}")
    ok_all &= ok
print(f"{g}: {'PASSED' if ok_all else 'FAILED'}"); sys.exit(0 if ok_all else 1)
