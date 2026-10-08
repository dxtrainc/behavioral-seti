import numpy as np, sys, os
sys.path.insert(0, os.path.expanduser("~/radio")); import clocks_true as CT
F = np.load(os.path.expanduser("~/newch/runs/reg_t2.npz")); names = list(F["names"])
f_eq = 1020 * CT.RATE["eq"]; f_core = 1130 * CT.RATE["core"]
print("eq k=1020 -> %.4f c/d; core k=1130 -> %.4f c/d; 39 - 3/27 = %.4f; resolution (91 d) %.4f c/d" % (f_eq, f_core, 39 - 3 / 27, 1 / 91))
print("p at eq k=1020 in every series (registered cross-checks: XY and YX, >= 2 bands):")
ks = F["ks|eq"]; j = int(np.flatnonzero(ks == 1020)[0])
for q, nm in enumerate(names):
    print("   %-16s %.1e" % (nm, F["rot|%d|eq" % q][j]))
