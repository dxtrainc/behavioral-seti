"""d17_evalB.py -- D17 Part B evaluation: B2 grey test at the TSI candidate frequencies; injection recovery with the registered
decision thresholds (B1: run's DECISION; single-harmonic: Bonferroni over counted single tests; B2: 10th smallest copy minimum)."""
import glob, numpy as np
T = np.load("runs/b2_true.npz"); f0 = T["f0"]; SER = ["TSI", "BLUE", "GREEN", "RED"]
cm = np.sort([float(np.load(f)["minp"]) for f in glob.glob("runs/b2_copies/c*.npz")]); THR_B2 = cm[9]
print(f"B2 threshold (10th smallest of {len(cm)} copy minima): {THR_B2:.3e}")
for fc in (4.50353, 2.25176, 0.75059):
    j = int(np.argmin(np.abs(f0 - fc))); row = []
    for q in SER:
        row.append(q + " " + " ".join("K%d:%.1e" % (K, float(T["%s_K%d_p" % (q, K)][j])) for K in (8, 16, 32)))
    print("f0 %.5f c/d (%.3f h): " % (f0[j], 24 / f0[j]) + " | ".join(row))
R1 = np.load("runs/b1_reg.npz"); DEC = float(R1["THR_DEC"]); S1 = 0.01 / 45225
print(f"B1 decision {DEC:.3e}; single-harmonic Bonferroni {S1:.3e}")
for name, fn, thr, has1 in (("B1", "runs/inj_b1.npy", DEC, True), ("B2", "runs/inj_b2.npy", THR_B2, False)):
    I = np.load(fn, allow_pickle=True); tab = {}
    for key, p, p1 in I:
        fr, per, eps, ps = key; k = (fr, per); tab.setdefault(k, {}).setdefault(eps, []).append((p < thr, p1 < S1))
    print(f"{name} injections (recovered of 5 phases: harmonic sum" + (" / single harmonic)" if has1 else ")"))
    for k in sorted(tab):
        cells = []
        for e in sorted(tab[k]):
            h = sum(a for a, b in tab[k][e]); s = sum(b for a, b in tab[k][e]); cells.append(f"{e:g} ppm {h}" + (f"/{s}" if has1 else ""))
        lab = f"{k[0]} m={k[1]}" if name == "B1" else f"{k[0]} P={k[1]*24:.2f} h"
        print(f"  {lab:22s} " + "  ".join(cells))
