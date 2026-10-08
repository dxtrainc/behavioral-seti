"""Blind round 1, analyst checks on the BLINDED files only (B2 candidate: halves + amplitude; B3 disc: masked tests)."""
import sys, os, math, numpy as np
R = os.path.expanduser("~/blind/round1")
sys.argv = ["fold_harps_aud.py", f"{R}/B2.npz", "1"]; sys.path.insert(0, os.path.expanduser("~/radio"))
import fold_harps_aud as H
print("HARPS-N series order in the pipeline:", getattr(H, "NAMES", None))
Z = np.load(f"{R}/B2.npz"); q = 0
t, v, s = Z[f"t{q}"], Z[f"v{q}"].astype(float), Z[f"s{q}"]
t, v, s, y, _ = H.cleaned(t, v, s); B = H.phases(t)
for k in (550, 1650):
    p_all = H.spec_tests(y, B["eqS"], np.array([k]))[0]
    tm = 0.5 * (t[0] + t[-1]); hv = [H.spec_tests(y[m], H.phases(t[m])["eqS"], np.array([k]))[0] for m in (t < tm, t >= tm)]
    z = 2 * np.mean(y * np.exp(-2j * np.pi * k * B["eqS"])); f = k * H.RATE["eqS"]
    print(f"B2 series {q+1} eqS k={k} ({24/f:.3f} h): p {p_all:.1e}; halves {hv[0]:.1e} {hv[1]:.1e}; fundamental amplitude |z| {abs(z):.3e} "
          f"(square-wave amplitude = |z| pi/4 at k=550: {abs(z)*math.pi/4:.3e}); phase {np.angle(z)/(2*np.pi):+.3f} cyc; cleaned rms {np.std(y):.3e}")
