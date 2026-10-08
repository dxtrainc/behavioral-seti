s = open("/home/dxtra/sdo/fold_disc16_orb_aud.py").read()
a = "allres = {c: [tests(c, s) for s in SC] for c in RATE}"
assert s.count(a) == 1
add = '''
tm = 0.5 * (t[0] + t[-1])
for cc, kk in (("carrS", 413), ("coreS", 438)):
    p_all = tests(cc, 1.0, only=kk)[0][1]; hv = []
    for sel in (t < tm, t >= tm):
        th, xh = t[sel], x0[sel]; wh = WIN[sel]
        po = 2 * np.pi * th / SIDDAY; xr_h = xh.copy()
        for w in np.unique(wh):
            s_ = wh == w
            if s_.sum() < 200: xr_h[s_] = np.nan; continue
            Am = np.column_stack([np.ones(s_.sum()), th[s_] - th[s_].mean()] + [f(n * po[s_]) for n in range(1, 9) for f in (np.cos, np.sin)])
            xr_h[s_] = xh[s_] - Am @ np.linalg.lstsq(Am, xh[s_], rcond=None)[0]
        ok = np.isfinite(xr_h); th, xr_h = th[ok], xr_h[ok]; yh = xr_h - runmean(th, xr_h, 1.0)
        ph = BASE[cc][sel][ok]; ph = ph - ph.min(); Phi = int(math.floor(ph.max())); keep = ph < Phi
        S = np.bincount(np.floor(ph[keep] * M).astype(np.int64), weights=yh[keep], minlength=Phi * M); P = np.abs(np.fft.rfft(S))**2
        m = kk * Phi; idx = m + J; okd = (idx % Phi != 0) & (idx > 0) & (idx < len(P)); r = P[m] / P[idx[okd]].mean(); n = okd.sum()
        hv.append((1 + r / n) ** (-n))
    z = 2 * np.mean(Y[1.0] * np.exp(-2j * np.pi * kk * BASE[cc])); f = kk * RATE[cc]
    print("B4 %s k=%d (%.4f h, %.4f c/d): p %.1e; halves %.1e %.1e; fundamental |z| %.3e (sine amp %.3e; square amp %.3e); phase %+.3f cyc" % (cc, kk, 24 / f, f, p_all, hv[0], hv[1], abs(z), abs(z), abs(z) * np.pi / 4, np.angle(z) / (2 * np.pi)), flush=True)
raise SystemExit
'''
open("/home/dxtra/blind/fold_disc16_b4checks.py", "w").write(s.replace(a, a + add))
