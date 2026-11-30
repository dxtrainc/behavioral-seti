"""Post-hoc: are the D3a max-T exceedance frequencies narrow lines in uniform time? (not registered)"""
import sys, os, importlib.util, numpy as np
os.chdir(os.path.expanduser("~/newch")); sys.argv = ["x", "ser_xrs18.npz", "/dev/null", "--nproc", "1"]
spec = importlib.util.spec_from_file_location("m", "m1_diag_newch.py"); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
F = [576.75927, 578.24003, 423.51473, 696.60133, 626.44276, 426.66574, 588.26957, 554.63667, 686.75044, 628.21271, 718.81745]
for q in range(len(m.VERS)):
    s, ver = m.VERS[q]; br = m.pipeline(m.R[:, s], ver); ii, y = br["short"]; t = m.T[ii]; y = y - y.mean()
    T0 = t.min(); span = t.max() - T0; d = np.floor(t - T0).astype(int); nd = d.max() + 1
    print(f"== {m.NAMES[s]} {ver}: n={len(y)} span {span:.1f} d", flush=True)
    for f in F:
        z = y * np.exp(-2j * np.pi * f * (t - T0))
        zb = np.bincount(d, weights=z.real, minlength=nd) + 1j * np.bincount(d, weights=z.imag, minlength=nd)
        tb = np.arange(nd) + 0.5; js = np.arange(-60, 61)
        P = np.array([abs(np.sum(zb * np.exp(-2j * np.pi * (j / span) * tb)))**2 for j in js])
        loc = P[np.abs(js) >= 5].mean(); jbest = js[np.argmax(P[np.abs(js) <= 2])] if True else 0
        h = len(zb) // 2
        ph = [np.angle(np.sum(zb[:h])), np.angle(np.sum(zb[h:]))]
        print(f"  f={f:.5f} ({86400/f:.1f} s): ratio at f {P[60]/loc:8.1f}, max |j|<=2 {P[np.abs(js)<=2].max()/loc:8.1f}; "
              f"halves amp {abs(np.sum(zb[:h]))/h:.2e} {abs(np.sum(zb[h:]))/(nd-h):.2e} phase {ph[0]:+.2f} {ph[1]:+.2f}", flush=True)
