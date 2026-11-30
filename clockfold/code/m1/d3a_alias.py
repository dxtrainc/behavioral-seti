"""Post-hoc: does the 10-s sampling comb, wrapped by the M-bin phase grid, land on the D3a exceedances? (not registered)"""
import sys, os, json, importlib.util, numpy as np
os.chdir(os.path.expanduser("~/newch")); sys.argv = ["x", "ser_xrs18.npz", "/dev/null", "--nproc", "1"]
spec = importlib.util.spec_from_file_location("m", "m1_diag_newch.py"); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
dt = np.diff(m.T) * 86400; print("cadence: median %.4f s, share within 0.01 s of median %.4f" % (np.median(dt), np.mean(np.abs(dt - np.median(dt)) < 0.01)))
def alias_hits(c, sc, kmin, kmax, nmax=12):
    """harmonics h (possibly fractional) where comb order n wraps: h = |n*Ks - round(n*Ks/M)*M|; Ks = comb rate in harmonics"""
    M = m.M_for(c); Ks = 86400.0 / (np.median(dt) * m.RATE[c] * sc); out = []
    for n in range(1, nmax + 1):
        h = abs(n * Ks - round(n * Ks / M) * M)
        if kmin <= h <= kmax: out.append((n, h))
    return out
R = json.load(open(os.path.expanduser("~/m1/runs/D3a_diag_diag.json"))); thr = 4.397e-08
print("exceedances: test k vs nearest wrapped comb harmonic")
for r in R:
    if r["p"] >= thr: break
    ks = m.ks_for(r["clock"]); H = alias_hits(r["clock"], r["sc"], ks[0], ks[-1])
    n, h = min(H, key=lambda x: abs(x[1] - r["k"])) if H else (None, np.nan)
    print(f"  {r['clock']:<6} sc {r['sc']:.5f} k={r['k']:<6} p={r['p']:.1e}  comb order n={n} at h={h:.2f}  (k - h = {r['k'] - h:+.2f})")
# how often does a wrapped comb harmonic fall within 0.5/Phi of an integer harmonic, across all 1000+40+1 clocks?
Phi = {c: int(np.floor((m.BASE[c].max() - m.BASE[c].min()))) for c in m.RATE}
def near(c, sc):
    ks = m.ks_for(c); return [(n, h) for n, h in alias_hits(c, sc, ks[0], ks[-1]) if abs(h - round(h)) * Phi[c] < 1.0]
print("true clock:", {c: near(c, 1.0) for c in m.RATE})
print("registered 40:", sum(1 for sc in m.SC[1:] if any(near(c, sc) for c in m.RATE)), "of 40 clocks have a comb alias within 1 FFT bin of a harmonic")
print("max-T 1000:", sum(1 for sc in m.SC_MT if any(near(c, sc) for c in m.RATE)), "of 1000")
