#!/usr/bin/env python3
"""Decision rules of RATE_SCAN_PREREG.txt applied to one rate_scan.py output: threshold (Bonferroni over all U and S tests),
null checks, S candidates (p_S < thr, <= 1e-3 x p_U, <= 1e-3 x min control p), and the U line list grouped within 2 res
(classification into sidelobes / instrument / halves / cross-instrument / unexplained is done in the follow-up).
Usage: rate_decide.py SCAN.npz"""
import sys, numpy as np
Z = np.load(sys.argv[1]); bands = sorted({k.split("|")[1] for k in Z.files if k.startswith("U|")})
NT = 0
for b in bands:
    NT += len(Z[f"U|{b}|p"]) + sum(len(Z[k]) for k in Z.files if k.startswith("S") and k.endswith(f"|{b}|p") and k[1:3].isdigit())
thr = 0.01 / NT; print(f"{sys.argv[1]}: {NT} tests (U + 11 S axes); Bonferroni threshold {thr:.2e}")
for b in bands:
    f = Z[f"U|{b}|f"]; pU = Z[f"U|{b}|p"]; Sk = sorted(k for k in Z.files if k.startswith("S") and k.endswith(f"|{b}|p") and k[1:3].isdigit())
    PS = np.vstack([Z[k] for k in Sk]); pSmin = PS.min(0); Pbest = np.array([int(Sk[i][1:3]) for i in PS.argmin(0)])
    Ck = [k for k in Z.files if k.startswith("C") and k.endswith(f"|{b}|p")]; pC = np.vstack([Z[k] for k in Ck]).min(0)
    span = 1.0 / np.median(np.diff(f))                                          # 1 res grid
    print(f"  band {b} {f.min():.3f}-{f.max():.3f} c/d, {len(f)} freqs: null p<0.01 U {100*np.mean(pU<0.01):.2f}%  S {100*np.mean(PS<0.01):.2f}%  "
          f"controls {100*np.mean(np.vstack([Z[k] for k in Ck])<0.01):.2f}%; min U {pU.min():.1e} S {pSmin.min():.1e} C {pC.min():.1e}")
    cand = np.flatnonzero((pSmin < thr) & (pSmin <= 1e-3 * pU) & (pSmin <= 1e-3 * pC))
    print(f"    S CANDIDATES: {len(cand)}" + "".join(f"\n      f {f[i]:.5f} c/d ({24/f[i]:.3f} h) P {Pbest[i]} d: p_S {pSmin[i]:.1e} p_U {pU[i]:.1e} p_C {pC[i]:.1e}" for i in cand[:20]))
    idx = np.flatnonzero(pU < thr); groups = []
    for i in idx[np.argsort(pU[idx])]:
        if all(abs(f[i] - f[j]) > 2.0 / span for j in groups): groups.append(i)
    print(f"    U LINES past the threshold (grouped within 2 res): {len(groups)}" + "".join(
        f"\n      f {f[i]:.5f} c/d ({24/f[i]:.3f} h): p_U {pU[i]:.1e}  (best S {pSmin[i]:.1e} at P {Pbest[i]})" for i in sorted(groups, key=lambda i: f[i])[:40]))
