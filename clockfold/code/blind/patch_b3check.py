p = "/home/dxtra/blind/fold_disc16_checks5_B3.py"; s = open(p).read()
a1 = "yh = xr_h - runmean(th, xr_h, 1.0)"; a2 = "z = 2 * np.mean(Y[1.0] * np.exp"
assert s.count(a1) == 1 and s.count(a2) == 1
s = s.replace(a1, "yh = xr_h - runmean(th, xr_h, 10.0 if kk * RATE[cc] < 1.0 else 1.0)").replace(a2, "z = 2 * np.mean(Y[10.0 if kk * RATE[cc] < 1.0 else 1.0] * np.exp")
open(p, "w").write(s); print("patched")
