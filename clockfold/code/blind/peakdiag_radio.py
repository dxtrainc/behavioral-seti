"""Peak-frequency diagnostic for a masked test in a fold_radio / fold_harps pipeline: masking wrong-clock lines near the
true harmonic (offset in resolution elements) and a fine scan of the true clock's scale (peak offset).
Usage: peakdiag_radio.py MODULE NPZ SERIES CLOCK K"""
import sys, os, math, numpy as np
sys.path.insert(0, os.path.expanduser("~/blind")); from peakrule import verdict
MOD, NPZ, Q, CC, KK = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4], int(sys.argv[5])
sys.argv = [MOD + ".py", NPZ, "1"]; sys.path.insert(0, os.path.expanduser("~/radio"))
H = __import__(MOD)
Z = np.load(NPZ); t, v = Z[f"t{Q}"], Z[f"v{Q}"].astype(float); s = Z[f"s{Q}"] if f"s{Q}" in Z.files else np.zeros(len(t), int)
t, v, s, y, _ = H.cleaned(t, v, s); B = H.phases(t); SPAN = t[-1] - t[0]; f0 = KK * H.RATE[CC]
rng = np.random.default_rng(11); SC = 1 + rng.choice([-1, 1], 40) * rng.uniform(0.015, 0.025, 40)
P0 = float(H.spec_tests(y, B[CC], np.array([KK]))[0]); DL = []
print(f"== series {Q} {CC} k={KK} ({24/f0:.4f} h); p {P0:.1e}; 1 res = {1/SPAN:.3e} c/d", flush=True)
for c in B:
    if c not in H.RATE: continue
    for si, sc in enumerate(SC):
        kc = int(round(f0 / (H.RATE[c] * sc)))
        for k in (kc - 1, kc, kc + 1):
            f = k * sc * H.RATE[c]
            if k > 0 and abs(f - f0) < 2.0 / SPAN:
                p = H.spec_tests(y, B[c] * sc, np.array([k]))[0]
                if p < 1e-4: DL.append((f - f0) * SPAN); print(f"   masking line: {c:5s} wrong #{si+1:2d} (x{sc:.4f}) k'={k:4d} offset {(f - f0) * SPAN:+.3f} res  p {p:.1e}", flush=True)
dg = np.arange(-1.0, 1.0001, 0.01); pw = np.array([abs(np.mean(y * np.exp(-2j * np.pi * KK * (1 + d / (SPAN * f0)) * B[CC])))**2 for d in dg])
i = int(np.argmax(pw)); di = 0.5 * (pw[i-1] - pw[i+1]) / (pw[i-1] - 2 * pw[i] + pw[i+1]) if 0 < i < len(pw) - 1 else 0.0
print(f"   fine scan: peak at {dg[i] + 0.01 * di:+.4f} res; power at 0 / peak = {pw[100] / pw[i]:.3f}", flush=True)
r, sig, ok, why = verdict(P0, 112, dg[i] + 0.01 * di, DL); print(f"   AMENDMENT 3: {'PEAK CANDIDATE' if ok else 'not a candidate'} ({why})", flush=True)
