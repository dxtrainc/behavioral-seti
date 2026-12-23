#!/usr/bin/env python3
# D25 POWER CALCULATION (simulation only; no solar data is read). Study 3 of the PI's solar-magnetic-field note:
# is a code in the sequence of solar cycles (their lengths and timing) detectable with the cycles that exist?
#
# SHELVE RULE, WRITTEN BEFORE THE FIRST RUN: each pattern below is simulated in its STRONGEST form that still gives
# the observed scatter of cycle lengths (sd 1.2 yr). If, on the longest sample (96 cycles), no pattern reaches 80%
# power at a family-wise 1% level (three tests, 0.33% each), the study is shelved without drafting a registration.
#
# Samples:  S24 = 24 sunspot cycles, minima timed to 0.3 yr.
#           S96 = 72 cycles from annual carbon-14 (timed to 1.0 yr) followed by the 24 sunspot cycles.
# Null (natural): cycle lengths independent, normal, mean 11.0, sd 1.2 yr (a random walk of phase), plus timing error.
# Patterns:
#   CLOCK   minima on a strict clock of 11.0 yr with independent jitter; jitter sd chosen so that the lengths have
#           the same sd as the null (0.85 yr). Also weaker forms: a clock plus a random-walk part.
#   LEVELS  two cycle lengths, 11 - d and 11 + d, in random order, with within-level scatter s, d^2 + s^2 = 1.2^2.
#   REPEAT  a fixed sequence of m lengths (m = 2..8, drawn once from the null) repeated, with added scatter s;
#           total sd 1.2.
# Statistics (one per pattern, each calibrated on 20,000 null realisations of the same sample):
#   CLOCK   rms of the residuals of minimum time against cycle number (straight-line fit), over the sd of the lengths; low = clock
#   LEVELS  excess kurtosis of the lengths; low = two levels
#   REPEAT  largest autocorrelation of the lengths at lags 2 to 8; high = repetition
import numpy as np
rng = np.random.default_rng([25, 1]); SD = 1.2; ALPHA = 0.01 / 3
def terr(n, kind): return np.r_[np.full(n - 24 + 1, 1.0), np.full(24, 0.3)][-(n + 1):] if kind == "S96" else np.full(n + 1, 0.3)
def observe(true_minima, n, kind): return true_minima + rng.normal(0, 1, n + 1) * terr(n, kind)
def stats(t):
    L = np.diff(t); k = np.arange(len(t)); r = t - np.polyval(np.polyfit(k, t, 1), k); x = L - L.mean(); v = x.var()
    ac = max(np.sum(x[m:] * x[:-m]) / (len(x) * v) for m in range(2, 9))
    return r.std() / L.std(), np.mean(x ** 4) / v ** 2 - 3, ac
def null(n, kind): return observe(np.r_[0, np.cumsum(rng.normal(11.0, SD, n))], n, kind)
def clock(n, kind, frac):      # frac = share of the length variance that is a random walk; the rest is clock jitter
    walk = np.r_[0, np.cumsum(rng.normal(0, SD * np.sqrt(frac), n))]; jit = rng.normal(0, SD * np.sqrt((1 - frac) / 2), n + 1)
    return observe(11.0 * np.arange(n + 1) + walk + jit, n, kind)
def levels(n, kind, d):
    s = np.sqrt(max(SD ** 2 - d ** 2, 0)); L = 11.0 + d * rng.choice([-1, 1], n) + rng.normal(0, s, n); return observe(np.r_[0, np.cumsum(L)], n, kind)
def repeat(n, kind, m, share):  # share = share of the variance in the repeated sequence
    base = rng.normal(0, 1, m); base = (base - base.mean()) / base.std() * SD * np.sqrt(share)
    L = 11.0 + np.resize(base, n) + rng.normal(0, SD * np.sqrt(1 - share), n); return observe(np.r_[0, np.cumsum(L)], n, kind)
print("D25 POWER (simulation only) | family-wise 1%%: each of three tests at %.2f%% | 20,000 null and 4,000 pattern realisations per line" % (100 * ALPHA))
for kind, n in (("S24", 24), ("S96", 96)):
    N = np.array([stats(null(n, kind)) for _ in range(20000)]); qc, qk, qa = np.quantile(N[:, 0], ALPHA), np.quantile(N[:, 1], ALPHA), np.quantile(N[:, 2], 1 - ALPHA)
    print("\nSAMPLE %s (%d cycles) | null medians: clock statistic %.2f, kurtosis %+.2f, largest autocorrelation %.2f | cut-offs %.2f, %+.2f, %.2f" % (kind, n, np.median(N[:, 0]), np.median(N[:, 1]), np.median(N[:, 2]), qc, qk, qa))
    pw = lambda gen, col, q, low: 100 * np.mean([(stats(gen())[col] < q) if low else (stats(gen())[col] > q) for _ in range(4000)])
    for frac in (0.0, 0.1, 0.25, 0.5):
        print("   CLOCK   random-walk share of the length variance %.2f (0 = pure clock): power %5.1f%%" % (frac, pw(lambda: clock(n, kind, frac), 0, qc, True)))
    for d in (1.2, 1.15, 1.1, 1.0, 0.9):
        print("   LEVELS  half-separation %.2f yr, within-level sd %.2f yr: power %5.1f%%" % (d, np.sqrt(SD ** 2 - d ** 2), pw(lambda: levels(n, kind, d), 1, qk, True)))
    for m in (2, 4, 8):
        for share in (1.0, 0.75, 0.5):
            print("   REPEAT  sequence of %d lengths, share of variance in the sequence %.2f: power %5.1f%%" % (m, share, pw(lambda: repeat(n, kind, m, share), 2, qa, False)))
