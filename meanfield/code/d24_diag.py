# where do surrogate maxima of the candidate family fall? (surrogates only)
import numpy as np
from d24_lib import *
j0, x = load(); n = len(x); y, ok = detrend(x); f = grid(n); FAM = families(f, n); m = FAM["candidate"]
rng = np.random.default_rng([24, 2]); pk = []; allz = []
for i in range(300):
    z = zspec(y * surrogate(y, rng), n); zz = np.where(m, z, -1); j = int(np.argmax(zz)); pk.append((zz[j], 1 / f[j]))
    if i < 40: allz.append(z[m])
pk = np.array(pk); o = np.argsort(pk[:, 0])[::-1]
print("largest 25 surrogate maxima (value, period d):", ", ".join("%.0f@%.2f" % tuple(pk[i]) for i in o[:25]))
print("maxima by period: " + ", ".join("%s: n %d med %.1f max %.0f" % (b, ((pk[:, 1] >= b[0]) & (pk[:, 1] < b[1])).sum(), np.median(pk[(pk[:, 1] >= b[0]) & (pk[:, 1] < b[1]), 0]) if ((pk[:, 1] >= b[0]) & (pk[:, 1] < b[1])).any() else 0, pk[(pk[:, 1] >= b[0]) & (pk[:, 1] < b[1]), 0].max() if ((pk[:, 1] >= b[0]) & (pk[:, 1] < b[1])).any() else 0) for b in ((2, 4), (4, 8), (10.34, 12), (15.5, 24), (31, 40), (40, 60), (60, 120))))
a = np.concatenate(allz); print("distribution of z over candidate bins in 40 surrogates: mean %.3f, fraction > 5: %.5f (exp: %.5f), > 10: %.6f (exp %.6f), > 15: %.7f (exp %.7f)" % (a.mean(), np.mean(a > 5), np.exp(-5), np.mean(a > 10), np.exp(-10), np.mean(a > 15), np.exp(-15)))
