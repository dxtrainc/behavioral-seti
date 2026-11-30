import os, sys, time, importlib.util, numpy as np
os.chdir(os.path.expanduser("~/d17")); sys.argv = ["d17b.py", "/dev/null", "1"]
spec = importlib.util.spec_from_file_location("m", "d17b.py"); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
t = time.time(); prep = m.series("GREEN"); print("prep", round(time.time() - t, 1)); m.TOL = 2.0 / 9960
tt, Y = prep
t = time.time(); ph = m.clock_base("carr", tt); print("clock_base", round(time.time() - t, 2))
t = time.time(); ph2 = m.clock_base("carr", tt); print("clock_base cached", round(time.time() - t, 2))
p_ = ph - ph.min(); Phi = int(np.floor(p_.max())); keep = p_ < Phi
t = time.time(); S = np.bincount(np.floor(p_[keep] * m.M).astype(np.int64), weights=Y[1][keep], minlength=Phi * m.M); print("bincount", round(time.time() - t, 2), "len", len(S))
t = time.time(); P = np.abs(m.sfft.rfft(S, workers=1))**2; print("rfft", round(time.time() - t, 2))
t = time.time(); r = m.harm(prep, "carr", 1.0); print("harm total", round(time.time() - t, 2), "ks", len(r[0]))
