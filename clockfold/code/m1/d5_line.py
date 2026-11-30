"""Post-hoc: is D5's 72 c/d a line in uniform time? (not registered)"""
import sys, os, importlib.util, numpy as np
os.chdir(os.path.expanduser("~/d5")); sys.argv = ["x", "ser_eui.npz", "/dev/null", "--nproc", "1"]
spec = importlib.util.spec_from_file_location("m", "m1_diag_d5.py"); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
for q in range(len(m.VERS)):
    s, ver = m.VERS[q]; br = m.pipeline(m.R[:, s], ver); ii, y = br["short"]; t = m.T[ii]; y = y - y.mean(); T0 = t.min(); span = t.max() - T0
    d = np.floor(t - T0).astype(int); nd = d.max() + 1; tb = np.arange(nd) + 0.5; out = []
    for f in (72.0, 144.0):
        z = y * np.exp(-2j * np.pi * f * (t - T0)); zb = np.bincount(d, weights=z.real, minlength=nd) + 1j * np.bincount(d, weights=z.imag, minlength=nd)
        js = np.arange(-60, 61); P = np.array([abs(np.sum(zb * np.exp(-2j * np.pi * (j / span) * tb)))**2 for j in js])
        h = nd // 2; out.append(f"f={f:.0f}: ratio {P[60] / P[np.abs(js) >= 5].mean():7.1f}, halves phase {np.angle(zb[:h].sum()):+.2f} {np.angle(zb[h:].sum()):+.2f}")
    print(f"{m.NAMES[s]} {ver}: " + "; ".join(out), flush=True)
