#!/usr/bin/env python3
# D23 estimator check: move each 36-day segment's spectrum by a known amount and measure the change of the estimated shift.
import numpy as np, os
from astropy.io import fits
from d23_feas import windows, shift_of, DT
d = fits.open(os.path.expanduser("~/virgo/GOLF_26y_MEAN.fits"), memmap=True)[0].data
Ld = 36; n = int(Ld * 86400 / DT); nseg = len(d) // n; f = np.fft.rfftfreq(n, DT) * 1e6; df = f[1] - f[0]; band = (f > 2200) & (f < 3900); fb = f[band]
spec = []
for i in range(nseg):
    x = np.array(d[i * n:(i + 1) * n], dtype=np.float64); ok = x != 0
    if ok.mean() < 0.7: continue
    x[ok] -= x[ok].mean(); P = np.abs(np.fft.rfft(x)[band]) ** 2; spec.append(P / P.sum())
R = np.mean(spec, axis=0); pad = int(round(5.0 / df))
def mk(kind):
    m = np.zeros(len(fb), bool)
    for a, b in windows(kind): m |= (fb >= a) & (fb <= b)
    m[:pad + 1] = False; m[-pad - 1:] = False; return m
MA, MB = mk("A"), mk("B")
def est(P): return 0.5 * (shift_of(P, R, MA, df) + shift_of(P, R, MB, df))
base = np.array([est(P) for P in spec])
print("D23 ESTIMATOR LINEARITY | 36-day segments %d | each spectrum moved by a known amount (linear interpolation), reference unchanged" % len(spec))
for delta in (-0.4, -0.2, -0.1, -0.05, 0.05, 0.1, 0.2, 0.4):
    e = np.array([est(np.interp(fb - delta, fb, P)) for P in spec]) - base; g = np.isfinite(e)
    print("   moved %+.2f uHz: mean change %+.4f (ratio %.3f) | sd of the change %.4f | fits failed %d" % (delta, e[g].mean(), e[g].mean() / delta, e[g].std(), (~g).sum()))
