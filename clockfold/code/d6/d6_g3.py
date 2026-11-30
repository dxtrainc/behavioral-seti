"""d6_g3.py PART -- G3 background gate (D6_PREREG): aggregate counts only, registered run vs the 50 dry runs."""
import sys, glob, numpy as np
p = sys.argv[1]
fs = sorted(glob.glob(f"runs/dry_s*_{p}.npz"))
d3 = np.mean([np.mean(np.load(f)["P"] < 1e-3) for f in fs]); d2 = np.mean([np.mean(np.load(f)["P"] < 1e-2) for f in fs])
P = np.load(f"runs/reg_{p}.npz")["P"]; r = np.mean(P < 1e-3)
verdict = "PASSED" if r <= 3 * d3 else "FAILED: not informative"
print(f"G3 {p}: {len(P)} counted tests; below 1e-3: registered {100*r:.4f}% vs dry mean {100*d3:.4f}% over {len(fs)} runs "
      f"(ratio {r/d3:.2f}, limit 3) -> {verdict}; below 0.01: {100*np.mean(P < 0.01):.3f}% vs dry {100*d2:.3f}%")
