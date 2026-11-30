#!/usr/bin/env python3
"""D17 Part B gate G4 (positive controls, D17_PREREG.txt): (a) the 2012 Venus and 2016 Mercury transits must be recovered
as dips in the Part B prepared series (2-min, 5-sigma clip per 27 d, 1-d detrend); also reported without the clip, to show
what the clip does; (b) the 5-minute oscillation (k = 1 on the GOLF p-mode clock) must be recovered (p < 1e-6) in the prepared
series, folded as the colour test's Part B (0.25-d running-mean detrend). Recovered dip = depth < 0 at SNR >= 5 (mean in the
transit core against the scatter of +-2 d around it)."""
import os, sys, importlib.util, numpy as np
os.chdir(os.path.expanduser("~/d17")); sys.argv = ["d17b.py", "/dev/null", "1"]
spec = importlib.util.spec_from_file_location("b1", "d17b.py"); b1 = importlib.util.module_from_spec(spec); spec.loader.exec_module(b1)
sys.argv = ["fold_norp_pmode.py", os.path.expanduser("~/radio/red"), "8"]; sys.path.insert(0, os.path.expanduser("~/radio")); import fold_norp_pmode as F
D2010 = lambda s: (np.datetime64(s) - np.datetime64("2010-01-01T00:00:00")).astype("timedelta64[s]").astype(float) / 86400.0
TRANSITS = {"Venus 2012": ("2012-06-05T22:30", "2012-06-06T04:30", 1000.0), "Mercury 2016": ("2016-05-09T11:30", "2016-05-09T18:20", 30.0)}
def raw2(q):
    x = b1.Z[q].astype(np.float64); x2 = np.nanmean(x[:2 * b1.N2].reshape(-1, 2), 1); g = np.isfinite(x2); return b1.t2[g], x2[g]
def dip(tt, y, a, b):
    core = (tt >= a) & (tt <= b); ref = (np.abs(tt - (a + b) / 2) < 2.0) & ((tt < a - 0.5) | (tt > b + 0.5))
    if core.sum() < 10 or ref.sum() < 100: return None
    d = y[core].mean() - y[ref].mean(); e = y[ref].std() / np.sqrt(core.sum()); return d, d / e, int(core.sum())
ok_all = True
tg, phm, gapm = F.golf_full("MEAN"); _, _, g1 = F.golf_full("PM1"); _, _, g2 = F.golf_full("PM2"); gp = gapm | g1 | g2
for q in b1.SER:
    tt, Y = b1.series(q); t0r, x0r = raw2(q)
    for name, (sa, sb, expect) in TRANSITS.items():
        a, b = D2010(sa), D2010(sb); r = dip(tt, Y[1], a, b)
        u = x0r - b1.runmean(t0r, x0r, 1.0); r0 = dip(t0r, u, a, b)
        n_exp = int(round((b - a) * 720)); rec = r is not None and r[0] < 0 and r[1] <= -5
        ok_all &= rec
        print(f"{q} {name} (~{expect:g} ppm expected): prepared {('depth %.0f ppm, SNR %.1f, %d of %d samples kept' % (r[0], r[1], r[2], n_exp)) if r else 'no data'}"
              f" -> {'RECOVERED' if rec else 'NOT RECOVERED'}; without the clip {('depth %.0f ppm, SNR %.1f, %d samples' % r0) if r0 else 'no data'}", flush=True)
    x = Y[1]                                                      # prepared series; then the colour test 0.25-d detrend
    idx = np.clip(np.round((tt - tg[0]) * 86400 / F.DTG).astype(np.int64), 0, len(tg) - 1)
    ok = (tt >= tg[0]) & (tt <= tg[-1]) & ~gp[idx]; ps = np.interp(tt[ok], tg, phm); yy = x[ok] - b1.runmean(tt[ok], x[ok], 0.25)
    r1 = F.fold(yy, ps, [1]); rec = bool(r1) and r1[0][2] < 1e-6; ok_all &= rec
    print(f"{q} 5-min oscillation, k=1 on the GOLF p-mode clock: " + (f"r {r1[0][1]:.1f}, p {r1[0][2]:.1e}" if r1 else "n/a") + f" -> {'RECOVERED' if rec else 'NOT RECOVERED'}", flush=True)
print(f"G4 Part B: {'PASSED' if ok_all else 'FAILED (see lines above)'}")
