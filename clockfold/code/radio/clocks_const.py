"""Constant clocks for Test 24 (TEST24_CONSTCLOCK_PREREG.txt + Amendment 1): uniform phase f0 t, f0 = physical constant x
alpha^n (CODATA 2018). Same interface as clocks_true.py: RATE (cycles/day), bases(t, phic), INJ, k_same; plus
ks_between (harmonics with period in a pipeline's registered bit range) and M_ks (COMMON Amendment 1 bins per cycle)."""
import math, numpy as np
ALPHA = 7.2973525693e-3
NUH, RYD, COMPTON = 1420405751.768, 3.2898419602508e15, 299792458 / 2.42631023867e-12
F0 = {"Ha6": NUH * ALPHA**6, "Ha7": NUH * ALPHA**7, "Ra9": RYD * ALPHA**9, "Ra10": RYD * ALPHA**10,
      "Ca11": COMPTON * ALPHA**11, "Ca12": COMPTON * ALPHA**12}
RATE = {c: f * 86400.0 for c, f in F0.items()}                    # cycles per day
INJ = ("Ha7", "Ra10", "Ca12")                                     # the multi-day clocks (Amendment 1, item 4)
def bases(t, phic=None): return {c: np.asarray(t, float) * r for c, r in RATE.items()}
def k_same(c, k_carr): return max(1, int(round(k_carr * (1 / 27.2753) / RATE[c])))
def ks_between(c, pmin_d, pmax_d):
    lo = max(1, math.ceil(1 / (pmax_d * RATE[c]) - 1e-9)); hi = math.floor(1 / (pmin_d * RATE[c]) + 1e-9); return np.arange(lo, hi + 1)
def M_ks(ks): return max(16, 1 << int(math.ceil(math.log2(4 * max(int(np.max(ks)), 1)))))
