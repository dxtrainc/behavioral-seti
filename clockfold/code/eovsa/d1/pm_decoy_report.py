#!/usr/bin/env python3
"""POST-HOC report on the p-mode power dumps (key 1305, true clock si=0, bit k=4): signal power, decoy mean/median/max,
decoy power vs offset from the bit frequency; injected vs clean Q4 (leakage into decoys?) and Q4 vs Q2."""
import numpy as np, os
Q = os.path.expanduser("~/eovsa/d1/qcheck"); D = {n: np.load(f"{Q}/fpd_{n}.npz.pmdump.npz") for n in ("q2inj", "q4inj", "q4clean")}
for p in (0, 1):
    print(f"pol {'XY'[p]}, bit k=4, true clock")
    for n, z in D.items():
        Pw = z[f"{p}|0|4"][0]; fr = z[f"fr|{p}|0|4"]; d = Pw[1:]; nd = len(d); r = Pw[0] / d.mean(); pv = (1 + r / nd) ** (-nd)
        off = (fr[1:] - fr[0]) / (fr[1] - fr[0]) if nd else []
        near = np.abs(fr[1:] - fr[0]) <= np.median(np.abs(fr[1:] - fr[0]))
        print(f"  {n:8s} signal {Pw[0]:.3e}  decoys n={nd} mean {d.mean():.3e} median {np.median(d):.3e} max {d.max():.3e}  "
              f"r {r:.1f}  p {pv:.1e}  inner-half/outer-half decoy mean {d[near].mean()/d[~near].mean():.2f}")
    a, b = D["q4inj"][f"{p}|0|4"][0], D["q4clean"][f"{p}|0|4"][0]
    print(f"  Q4 injected/clean: signal x{a[0]/b[0]:.2f}, decoy mean x{a[1:].mean()/b[1:].mean():.2f}, decoy max x{a[1:].max()/b[1:].max():.2f}")
    fr = D["q4inj"][f"fr|{p}|0|4"]; o = np.argsort(np.abs(fr[1:] - fr[0]))
    print("  Q4 injected, 8 decoys nearest the bit: " + ", ".join(f"{D['q4inj'][f'{p}|0|4'][0][1:][i]/D['q4clean'][f'{p}|0|4'][0][1:][i]:.1f}x" for i in o[:8]) + "  (injected/clean)")
