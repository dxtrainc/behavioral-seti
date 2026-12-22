#!/usr/bin/env python3
# D23 power of the complete candidate rule (threshold + checks a, c, d) on control series only.
# A sinusoid of the same amplitude is added to both halves of both instruments (a solar signal); separately, to GOLF
# alone (an instrumental signal), which check (d) should reject.
import numpy as np
from d23_lib import *
t, F, A, B = load(); VA, VB = load_virgo(); n = len(t); X = design(t, F); f = freqs(t); C, S_ = basis(t, f); M = masks(f)
Dg, Dv = (A - B) / 2, (VA - VB) / 2; NUL = {"GOLF": null_sets(Dg, X, C, S_, 0), "VIRGO": null_sets(Dv, X, C, S_, 20), "DIFF": null_sets(Dg - Dv, X, C, S_, 30)}
m = M["candidate"]; thr = np.sort(NUL["GOLF"][1][:, m].max(1))[-10]
def rule(gA, gB, vA, vB):
    y, yv = (gA + gB) / 2, (vA + vB) / 2; z = pgram(resid(y, X), C, S_) / NUL["GOLF"][0]; zz = np.where(m, z, -1); j = int(np.argmax(zz))
    if zz[j] <= thr: return 0, j
    q = lambda s, pc: np.percentile(NUL[s][1][:, j], pc); ra, rb, rg, rv = resid(gA, X), resid(gB, X), resid(y, X), resid(yv, X)
    za, zb = pgram(ra, C, S_)[j] / NUL["GOLF"][0][j], pgram(rb, C, S_)[j] / NUL["GOLF"][0][j]
    ca = za > q("GOLF", 95) and zb > q("GOLF", 95) and abs(np.degrees(np.angle(cplx(ra, C, S_)[j] * np.conj(cplx(rb, C, S_)[j])))) <= 60
    cc = pgram(rv, C, S_)[j] / NUL["VIRGO"][0][j] > q("VIRGO", 95) and abs(np.degrees(np.angle(cplx(rg, C, S_)[j] * np.conj(cplx(rv, C, S_)[j])))) <= 60
    cd = pgram(resid(y - yv, X), C, S_)[j] / NUL["DIFF"][0][j] < q("DIFF", 99)
    return (2 if (ca and cc and cd) else 1), j
rng = np.random.default_rng([23, 5])
print("D23 POWER OF THE COMPLETE RULE (control series only) | 300 draws per amplitude | above = family maximum above threshold at the injected period (within 2 steps); candidate = above and checks (a), (c), (d) hold. Check (b) concerns the activity indices and is not exercised here.")
for kind in ("solar: in both instruments", "instrumental: in GOLF only"):
    for amp in (0.0, 0.03, 0.04, 0.05, 0.06, 0.08):
        ab = ca = 0
        for _ in range(300):
            a, b = FAM["candidate"][rng.integers(2)]; Pp = rng.uniform(a, b); s = amp * np.sin(2 * np.pi * (t - t.min()) / Pp + rng.uniform(0, 2 * np.pi))
            r1, r2 = rng.choice([-1, 1], n), rng.choice([-1, 1], n); y, e, yv, ev = Dg * r1, Dg * r2, Dv * r1, Dv * r2
            sv = s if kind.startswith("solar") else 0
            k, j = rule(y + e + s, y - e + s, yv + ev + sv, yv - ev + sv); near = abs(j - np.argmin(np.abs(f - 1 / Pp))) <= 2 or amp == 0
            ab += (k >= 1) and near; ca += (k == 2) and near
        print("   %-28s amplitude %.3f uHz: above threshold %5.1f%% | candidate %5.1f%%" % (kind, amp, 100 * ab / 300, 100 * ca / 300))
