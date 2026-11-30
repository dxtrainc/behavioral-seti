"""Diagnostic (synthetic test only): planted keys A, B - unmasked true-clock p at carr k=128, and the wrong-rate tests within TOL of
that frequency (the lines that would mask it). CPU, reuses d7_fold.py's functions."""
import sys, json, numpy as np
sys.argv = ["d7_fold.py", "/mnt/raid5/d7/synth/prep", "/mnt/raid5/d7/synth/keys.npz", "/tmp/d7diag", "--cpu"]
src = open("d7_fold.py").read(); src = src[:src.index("t0 = time.time()\nfor k0 in range(a, b, KD):")]; exec(src)
tr = json.load(open("/mnt/raid5/d7/synth/prep/truth.json"))
for lab in ("A", "B"):
    k = tr[f"idx{lab}"]; S = despread(Wall[k:k + 1]); g = GEOM[("carr", 0)]; p = fold_p(S, g)[0]; i = int(np.flatnonzero(g["ks"] == 128)[0])
    f0 = g["f"][i]; print(f"{lab}: true carr k=128 (f {f0:.4f} c/d) p = {p[i]:.2e}; true-clock notch {not g['cnt'][i]}")
    near = []
    for si in range(1, 41):
        gw = GEOM[("carr", si)]; pw = fold_p(S, gw)[0]; d = np.abs(gw["f"] - f0); j = np.flatnonzero(d < TOL)
        near += [(si, int(gw["ks"][jj]), float(d[jj] / TOL), float(pw[jj])) for jj in j]
    print(f"   wrong-rate carr tests within TOL of f0: {len(near)}; with p < 1e-4 (lines): {sum(1 for x in near if x[3] < 1e-4)}; "
          f"min line p {min([x[3] for x in near], default=1):.2e}")
