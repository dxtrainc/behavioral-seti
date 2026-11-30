#!/usr/bin/env python3
"""D12 dry-run gate (Amendment 2: one-sided null check) and, with --real, the background gate. Usage: d12_gate.py RUNDIR [--real]"""
import sys, glob, pickle, numpy as np
RD = sys.argv[1]; S = [pickle.load(open(f, "rb")) for f in sorted(glob.glob(f"{RD}/scr*.pkl"))]
def fams(r):
    return {"T1": np.array(r["T1"]), "T2": np.array(r["T2"]), "T3": np.concatenate([np.array(v) for v in r["T3"].values()]),
            "T4": np.concatenate([np.array(r["T4"]).ravel(), r["T4stack"], r["T4sun"]]), "T5": np.array([r["T5"]])}
N = S[0]["ntests"]; bonf = 0.01 / N; mins = np.array([r["pmin"] for r in S]); emp = np.sort(mins)[1]; final = min(bonf, emp)
allc = np.concatenate([r["counted"] for r in S]); f2 = (allc < 0.01).mean(); f3 = (allc < 1e-3).mean()
ok = f2 <= 0.02; lines = []
for k in ("T1", "T2", "T3", "T4", "T5"):
    v = np.concatenate([fams(r)[k] for r in S]); fk = (v < 0.01).mean(); lim = 0.025 if k == "T3" else 0.02
    if k != "T5" and fk > lim: ok = False
    lines.append(f"    {k}: {len(v) // len(S)} tests per realisation, pooled p<0.01 {fk * 100:.2f}% (fail above {lim * 100:.1f}%), p<1e-3 {(v < 1e-3).mean() * 100:.3f}%")
print(f"D12 DRY RUN: {len(S)} scrambled realisations, {N} counted tests each")
print(f"  pooled p<0.01 {f2 * 100:.3f}% (fail above 2%), p<1e-3 {f3 * 100:.4f}%  -> {'PASS' if ok else 'FAIL'}"); print("\n".join(lines))
print(f"  minimum p per realisation: {', '.join(f'{m:.1e}' for m in mins)}")
print(f"  Bonferroni {bonf:.3e}; second-lowest scrambled minimum {emp:.3e}; FINAL THRESHOLD {final:.3e}; scrambles below it: {(mins < final).sum()} of {len(S)}")
if "--real" in sys.argv:
    R = pickle.load(open(f"{RD}/reg.pkl", "rb")); fr = (R["counted"] < 1e-3).mean()
    print(f"BACKGROUND GATE: real p<1e-3 {fr * 100:.4f}% vs scrambled pooled {f3 * 100:.4f}% -> ratio {fr / max(f3, 1e-12):.2f} (gate <= 3) -> "
          f"{'PASS: results may be examined' if fr <= 3 * f3 else 'BACKGROUND-DOMINATED: nothing examined'}")
