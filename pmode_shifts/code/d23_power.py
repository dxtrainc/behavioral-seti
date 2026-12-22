#!/usr/bin/env python3
# D23 pre-seal power on CONTROL series only: D = (A - B)/2 with random signs per segment (measurement noise, no solar signal).
# The real series S and its order in time are not read.
import numpy as np, sys
from d23_lib import *
t, F, A, B = load(); D = (A - B) / 2; X = design(t, F); f = freqs(t); C, S_ = basis(t, f); M = masks(f); n = len(t)
print("D23 POWER (control series only) | 36-day segments %d | span %.1f yr | sd of D %.4f uHz | frequencies scored %d | per family: %s"
      % (n, (t.max() - t.min() + L) / 365.25, D.std(), len(f), {k: int(v.sum()) for k, v in M.items()}))
def stat(y): return pgram(resid(y, X), C, S_)
rng = np.random.default_rng([23, 1])
std = np.array([stat(D * rng.choice([-1, 1], n)) for _ in range(200)]); mu = std.mean(0)
rng = np.random.default_rng([23, 2])
mx = {k: [] for k in M}
for _ in range(1000):
    z = stat(D * rng.choice([-1, 1], n)) / mu
    for k in M: mx[k].append(z[M[k]].max())
thr = {k: np.sort(v)[-10] for k, v in mx.items()}
print("1% family thresholds on power/null-mean (10th largest of 1,000): " + ", ".join("%s %.2f" % (k, v) for k, v in thr.items()))
rng = np.random.default_rng([23, 3])
ex = {k: 0 for k in M}
for _ in range(1000):
    z = stat(D * rng.choice([-1, 1], n)) / mu
    for k in M: ex[k] += z[M[k]].max() > thr[k]
print("check on 1,000 further control realisations, fraction above threshold: " + ", ".join("%s %.3f" % (k, v / 1000) for k, v in ex.items()))
rng = np.random.default_rng([23, 4])
print("injection of a sinusoid (random period inside the family, random phase), 300 draws per amplitude; recovered = family maximum above threshold AND within 2 frequency steps of the injected period")
for fam in ("candidate", "lead_qbo"):
    for amp in (0.015, 0.02, 0.025, 0.03, 0.035, 0.04, 0.05, 0.06, 0.08):
        hit = 0
        for _ in range(300):
            a, b = FAM[fam][rng.integers(len(FAM[fam]))]; P = rng.uniform(a, b); ph = rng.uniform(0, 2 * np.pi)
            y = D * rng.choice([-1, 1], n) + amp * np.sin(2 * np.pi * (t - t.min()) / P + ph)
            z = stat(y) / mu; zz = np.where(M[fam], z, -1); j = np.argmax(zz)
            hit += (zz[j] > thr[fam]) and abs(j - np.argmin(np.abs(f - 1 / P))) <= 2
        print("   %-10s amplitude %.3f uHz (%.1f%% of the 0.53 uHz activity range): recovered %.0f%%" % (fam, amp, 100 * amp / 0.53, 100 * hit / 300))
