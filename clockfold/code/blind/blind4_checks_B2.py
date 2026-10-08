"""Blind round 4, analyst checks on BLINDED B2 only: series 1 (contrast) eqS k = 576 and 1728 - halves + amplitude."""
import sys, os, math, numpy as np
R = os.path.expanduser("~/blind/round4")
sys.argv = ["fold_harps_aud.py", f"{R}/B2.npz", "1"]; sys.path.insert(0, os.path.expanduser("~/radio"))
import fold_harps_aud as H
Z = np.load(f"{R}/B2.npz"); q = 0
t, v, s = Z[f"t{q}"], Z[f"v{q}"].astype(float), Z[f"s{q}"]
t, v, s, y, _ = H.cleaned(t, v, s); B = H.phases(t)
for c, k in (("eqS", 576), ("eqS", 1728)):
    p_all = H.spec_tests(y, B[c], np.array([k]))[0]; tm = 0.5 * (t[0] + t[-1])
    hv = [H.spec_tests(y[m], H.phases(t[m])[c], np.array([k]))[0] for m in (t < tm, t >= tm)]
    z = 2 * np.mean(y * np.exp(-2j * np.pi * k * B[c])); f = k * H.RATE[c]
    print(f"B2 series {q+1} (contrast) {c} k={k} ({24/f:.4f} h, {f:.4f} c/d): p {p_all:.1e}; halves {hv[0]:.1e} {hv[1]:.1e}; |z| {abs(z):.3e} (square amp {abs(z)*math.pi/4:.3e}); phase {np.angle(z)/(2*np.pi):+.3f}")
