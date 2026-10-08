"""Harmonic-family check (MASKED_CANDIDATE_PREREG Amendment 1) on Test 2's masked tests, from runs/reg_t2.npz (true-clock
p-values at every tested harmonic, per series and clock). Masked tests = true tests below the final threshold (none were
counted as passing, so every one below it was removed by the mask or a notch)."""
import numpy as np, sys, os
sys.path.insert(0, os.path.expanduser("~/radio")); import clocks_true as CT
F = np.load(os.path.expanduser("~/newch/runs/reg_t2.npz")); names = list(F["names"]); THR = 8.36e-9
NOTCH, SIDDAY = 2.5 / 27, 0.99727
def notch(f): a = abs(f - round(f)); b = abs(f - round(f * SIDDAY) / SIDDAY); return min(a, b) < NOTCH and f > 0.5
n = 0; fam = 0
for key in F.files:
    if not key.startswith("rot|"): continue
    _, q, c = key.split("|"); p = F[key]; ks = F[f"ks|{c}"]
    for i in np.flatnonzero(p < THR):
        k = int(ks[i]); f = k * CT.RATE[c]
        if notch(f): continue
        n += 1; odd = []
        for m in (3, 5, 7):
            j = np.flatnonzero(ks == m * k)
            if len(j) and not notch(m * f): odd.append((m, float(p[j[0]])))
        hit = any(pp < 1e-4 for _, pp in odd); fam += hit
        print(f"  {names[int(q)]:16s} {c:5s} k={k:5d} ({1440/f:7.2f} min) p {p[i]:.1e}; odd multiples: " + (", ".join(f"{m}k p {pp:.1e}" for m, pp in odd) or "none in range") + ("  -> FAMILY CANDIDATE" if hit else ""))
print(f"masked (not notched) true tests below {THR:.2e}: {n}; family candidates: {fam}")
