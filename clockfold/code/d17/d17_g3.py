"""d17_g3.py b1|b2 -- G3 background gate (D17_PREREG): aggregate counts only. B1: registered fraction of tests below 1e-3 vs the
50 dry runs' mean; B2: the true scan vs the 1,000 scrambled copies' mean; FAILED (not informative) above 3x."""
import sys, glob, numpy as np
part = sys.argv[1]
if part == "b1":
    d = [np.mean(np.load(f)["P"] < 1e-3) for f in sorted(glob.glob("runs/b1_dry_s*.npz"))]; P = np.load("runs/b1_reg.npz")["P"]
    r, n, d2 = np.mean(P < 1e-3), len(P), np.mean([np.mean(np.load(f)["P"] < 1e-2) for f in sorted(glob.glob("runs/b1_dry_s*.npz"))]); r2 = np.mean(P < 1e-2)
else:
    C = [np.load(f) for f in sorted(glob.glob("runs/b2_copies/c*.npz"))]; T = np.load("runs/b2_true.npz")
    d = [c["nbelow3"] / c["ntests"] for c in C]; d2 = np.mean([c["nbelow2"] / c["ntests"] for c in C])
    r, n, r2 = T["nbelow3"] / T["ntests"], int(T["ntests"]), T["nbelow2"] / T["ntests"]
m = float(np.mean(d)); ok = r <= 3 * m
print(f"G3 {part}: {n} tests; below 1e-3: {100*r:.4f}% vs null mean {100*m:.4f}% over {len(d)} runs (ratio {r/m:.2f}, limit 3) -> "
      f"{'PASSED' if ok else 'FAILED: not informative'}; below 0.01: {100*r2:.3f}% vs {100*d2:.3f}%")
