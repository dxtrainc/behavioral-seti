import sys, os, importlib.util, numpy as np, math
os.chdir(os.path.expanduser("~/newch")); sys.argv = ["x", "ser_xrs18.npz", "/dev/null", "--nproc", "1"]
spec = importlib.util.spec_from_file_location("m", "fold_newch.py"); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
s, ver = m.VERS[0]; br = m.pipeline(m.R[:, s], ver); ii, y = br["short"]; import json; _r = json.load(open(os.path.expanduser("~/m1/runs/D3a_diag_diag.json")))[0]; c = _r["clock"]; sc = _r["sc"]; print("sc exact", repr(sc), c, _r["k"]); M = m.M_for(c)
ph = m.BASE[c][ii] * sc; kk = np.array([13815, 13814, 13816, 10000])
print("y mean %.4f sd %.4f n %d" % (y.mean(), y.std(), len(y)))
for name, v in (("data", y), ("ones", np.ones_like(y)), ("data-mean", y - y.mean()), ("noise", np.random.default_rng(1).normal(size=len(y))), ("noise+1", 1 + np.random.default_rng(1).normal(size=len(y)))):
    print(name, ["%.1e" % p for p in m.spec_tests(v, ph, kk, M)])
# raw power profile around k*Phi for ones and data
p0 = ph - ph.min(); Phi = int(math.floor(p0.max())); keep = p0 < Phi
for name, v in (("data", y), ("ones", np.ones_like(y))):
    Sb = np.bincount(np.floor(p0[keep] * M).astype(np.int64), weights=v[keep], minlength=Phi * M); P = np.abs(np.fft.rfft(Sb))**2
    i0 = 13815 * Phi; print(name, "Phi", Phi, "P[i0-3:i0+4]/median(neigh)", np.round(P[i0 - 3:i0 + 4] / np.median(P[i0 - 60:i0 + 60]), 1))
