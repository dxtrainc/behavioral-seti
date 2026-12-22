#!/usr/bin/env python3
# D23: the same shift measurement on VIRGO SPM (intensity, 60 s), on GOLF's segment boundaries.
# Prints order-free numbers only; saves shifts_virgo_36.npz (not to be examined in time order before the seal).
import numpy as np, os, sys
from astropy.io import fits
from astropy.time import Time
from d23_feas import windows, shift_of, JD0
HOME = os.path.expanduser("~"); OUT = os.path.join(HOME, "d23"); Ld = 36; DT = 60.0; n = int(Ld * 86400 / DT); NSEG = 262
def series(ch):
    h = fits.open(os.path.join(HOME, "virgo/VIRGO-SPM-%s-L2-MISSIONLONG.fits" % ch), memmap=True); d = h[0].data
    t0 = Time(h[0].header["DATE-OBS"], scale="tai").jd; jd = t0 + d[:, 0].astype(np.float64) / 86400.0
    k = np.round((jd - JD0) * 86400.0 / DT).astype(np.int64); x = np.full(NSEG * n, np.nan); ok = (k >= 0) & (k < len(x)) & np.isfinite(d[:, 1])
    x[k[ok]] = d[ok, 1]; return x
def measure(x, tag):
    f = np.fft.rfftfreq(n, DT) * 1e6; df = f[1] - f[0]; band = (f > 2200) & (f < 3900); fb = f[band]; spec = [None] * NSEG; duty = np.zeros(NSEG)
    for i in range(NSEG):
        y = x[i * n:(i + 1) * n].copy(); ok = np.isfinite(y); duty[i] = ok.mean()
        if duty[i] < 0.7: continue
        y[ok] -= y[ok].mean(); y[~ok] = 0; Pw = np.abs(np.fft.rfft(y)[band]) ** 2; spec[i] = Pw / Pw.sum()
    good = [i for i in range(NSEG) if spec[i] is not None]; R = np.mean([spec[i] for i in good], axis=0); pad = int(round(5.0 / df))
    def mk(kind):
        m = np.zeros(len(fb), bool)
        for a, b in windows(kind): m |= (fb >= a) & (fb <= b)
        m[:pad + 1] = False; m[-pad - 1:] = False; return m
    MA, MB = mk("A"), mk("B"); A = np.full(NSEG, np.nan); B = np.full(NSEG, np.nan)
    for i in good: A[i] = shift_of(spec[i], R, MA, df); B[i] = shift_of(spec[i], R, MB, df)
    return A, B, duty
g = np.load(os.path.join(OUT, "shifts_36.npz")); F = g["f107"]; gA, gB = g["s_A"], g["s_B"]
print("D23 VIRGO SPM | 36-day segments on GOLF's boundaries | 60 s cadence | same mode windows and estimator; reference = mean VIRGO spectrum")
res = {}
chans = {c: series(c) for c in ("GREEN", "BLUE", "RED")}
chans["MEAN3"] = np.mean([chans[c] for c in ("GREEN", "BLUE", "RED")], axis=0)      # NaN where any channel is missing
for tag, x in chans.items():
    A, B, duty = measure(x, tag); res[tag] = (A, B, duty)
    ok = np.isfinite(A) & np.isfinite(B) & np.isfinite(gA) & np.isfinite(gB) & np.isfinite(F); S = (A + B) / 2; D = (A - B) / 2; gS = (gA + gB) / 2; gD = (gA - gB) / 2
    c = np.polyfit(F[ok], S[ok], 1); r = S[ok] - np.polyval(c, F[ok]); cg = np.polyfit(F[ok], gS[ok], 1); rg = gS[ok] - np.polyval(cg, F[ok])
    print("   %-5s segments with duty >= 0.7: %d | fitted in both halves and in GOLF: %d | shift vs F10.7 correlation %+.3f, slope %+.3f uHz per 100 sfu | noise of S (sd of D) %.4f uHz [GOLF %.4f] | rms about the line %.4f"
          % (tag, (duty >= 0.7).sum(), ok.sum(), np.corrcoef(F[ok], S[ok])[0, 1], c[0] * 100, D[ok].std(), gD[ok].std(), r.std()))
    print("         shared with GOLF (same modes, same excitation): correlation of the control series D %+.3f | of the residuals about the F10.7 line %+.3f | sd of (S_GOLF - S_VIRGO) %.4f, of (D_GOLF - D_VIRGO) %.4f"
          % (np.corrcoef(D[ok], gD[ok])[0, 1], np.corrcoef(r, rg)[0, 1], (gS[ok] - S[ok]).std(), (gD[ok] - D[ok]).std()))
np.savez(os.path.join(OUT, "shifts_virgo_36.npz"), **{"%s_%s" % (t_, k): v for t_, (A, B, du) in res.items() for k, v in (("A", A), ("B", B), ("duty", du))})
