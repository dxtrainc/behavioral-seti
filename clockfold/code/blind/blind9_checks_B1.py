"""Blind round 9, analyst checks on BLINDED B1 only: coreS k = 155, 465 at each frequency - halves + amplitude."""
import sys, os, math, numpy as np
R = os.path.expanduser("~/blind/round9")
sys.argv = ["fold_radio_aud.py", f"{R}/B1.npz", "1"]; sys.path.insert(0, os.path.expanduser("~/radio"))
import fold_radio_aud as H
Z = np.load(f"{R}/B1.npz"); print("keys", sorted(Z.files)[:12])
for q in range(4):
    t, v = Z[f"t{q}"], Z[f"v{q}"].astype(float); s = Z[f"s{q}"] if f"s{q}" in Z.files else np.zeros(len(t), int)
    t, v, s, y, _ = H.cleaned(t, v, s); B = H.phases(t)
    for c, k in (("coreS", 155), ("coreS", 465)):
        p_all = H.spec_tests(y, B[c], np.array([k]))[0]; tm = 0.5 * (t[0] + t[-1])
        hv = [H.spec_tests(y[m], H.phases(t[m])[c], np.array([k]))[0] for m in (t < tm, t >= tm)]
        z = 2 * np.mean(y * np.exp(-2j * np.pi * k * B[c])); f = k * H.RATE[c]
        print(f"B1 freq #{q} {c} k={k} ({24/f:.4f} h): p {p_all:.1e}; halves {hv[0]:.1e} {hv[1]:.1e}; |z| {abs(z):.3e} (sine {abs(z):.3e}; square {abs(z)*math.pi/4:.3e}); phase {np.angle(z)/(2*np.pi):+.3f}", flush=True)
