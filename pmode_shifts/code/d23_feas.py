#!/usr/bin/env python3
# D23 FEASIBILITY (not a search). How precisely can the mean p-mode frequency shift be measured from GOLF in short
# segments, and how much of it does surface activity (F10.7) explain?
# Only numbers that do not depend on the ORDER of the segments in time are printed: no residual is listed against date,
# no periodogram or autocorrelation of the residuals is computed. The shift series itself is saved for later use
# (shifts_<L>.npz) and is not to be plotted or examined before a registration is sealed.
import numpy as np, sys, os, warnings
from astropy.io import fits
from scipy.optimize import curve_fit
warnings.filterwarnings("ignore")
HOME = os.path.expanduser("~"); OUT = os.path.join(HOME, "d23")
DT = 20.0; JD0 = 2450184.5            # 1996-04-11T00:00 TAI
NU0, NU1, DNU = 3033.8, 3098.2, 135.1  # l=0 and l=1 frequencies at n=21 (uHz) and the large separation; windows are wide
ORD = range(17, 26)

def windows(kind):
    w = []
    for n in ORD:
        ev = (NU0 + DNU * (n - 21) - 25, NU0 + DNU * (n - 21) + 14)      # l = 2, 0 pair
        od = (NU1 + DNU * (n - 21) - 30, NU1 + DNU * (n - 21) + 14)      # l = 3, 1 pair
        if kind == "ALL": w += [ev, od]
        elif kind == "A" and n % 2 == 0: w += [ev, od]
        elif kind == "B" and n % 2 == 1: w += [ev, od]
        elif kind == "L02": w += [ev]
        elif kind == "L13": w += [od]
    return w

def gauss(x, a, m, s, c): return a * np.exp(-0.5 * ((x - m) / s) ** 2) + c

def shift_of(P, R, mask, df, maxlag_uhz=4.0):
    K = int(round(maxlag_uhz / df)); idx = np.flatnonzero(mask); lags = np.arange(-K, K + 1)
    C = np.array([np.sum(P[idx + k] * R[idx]) for k in lags]); x = lags * df
    try:
        p0 = [C.max() - np.median(C), x[np.argmax(C)], 1.0, np.median(C)]
        p, cov = curve_fit(gauss, x, C, p0=p0, maxfev=4000)
        if abs(p[1]) < maxlag_uhz * 0.8 and 0.2 < abs(p[2]) < 4: return p[1]
    except Exception: pass
    return np.nan

def run(Ldays):
    d = fits.open(os.path.join(HOME, "virgo/GOLF_26y_MEAN.fits"), memmap=True)[0].data
    n = int(Ldays * 86400 / DT); nseg = len(d) // n
    f = np.fft.rfftfreq(n, DT) * 1e6; df = f[1] - f[0]; band = (f > 2200) & (f < 3900)
    fb = f[band]; spec = []; duty = []; tmid = []
    for i in range(nseg):
        x = np.array(d[i * n:(i + 1) * n], dtype=np.float64); ok = x != 0
        duty.append(ok.mean()); tmid.append(JD0 + (i + 0.5) * Ldays)
        if ok.mean() < 0.7: spec.append(None); continue
        x[ok] -= x[ok].mean(); P = np.abs(np.fft.rfft(x)[band]) ** 2; spec.append(P / P.sum())
    good = [i for i in range(nseg) if spec[i] is not None]
    R = np.mean([spec[i] for i in good], axis=0)
    pad = int(round(5.0 / df))
    def mk(kind):
        m = np.zeros(len(fb), bool)
        for a, b in windows(kind): m |= (fb >= a) & (fb <= b)
        m[:pad + 1] = False; m[-pad - 1:] = False; return m
    kinds = ["ALL", "A", "B", "L02", "L13"]; M = {k: mk(k) for k in kinds}
    S = {k: np.full(nseg, np.nan) for k in kinds}
    for i in good:
        for k in kinds: S[k][i] = shift_of(spec[i], R, M[k], df)
    # activity: mean adjusted F10.7 over each segment
    a = np.genfromtxt(os.path.join(HOME, "f107.csv"), delimiter=",", skip_header=1); a = a[np.isfinite(a[:, 2]) & (a[:, 2] > 50) & (a[:, 2] < 500)]
    tm = np.array(tmid); F = np.array([np.mean(a[(a[:, 0] >= t - Ldays / 2) & (a[:, 0] < t + Ldays / 2), 2]) if np.any((a[:, 0] >= t - Ldays / 2) & (a[:, 0] < t + Ldays / 2)) else np.nan for t in tm])
    np.savez(os.path.join(OUT, "shifts_%d.npz" % Ldays), tmid=tm, duty=np.array(duty), f107=F, **{"s_" + k: S[k] for k in kinds})
    ok = np.isfinite(F) & np.all([np.isfinite(S[k]) for k in kinds], axis=0)
    print("\nSEGMENTS OF %d DAYS | resolution %.3f uHz | segments %d | duty >= 0.7: %d | all five shifts fitted and F10.7 available: %d | duty cycle of those [min, median] %.2f %.2f"
          % (Ldays, df, nseg, len(good), ok.sum(), np.min(np.array(duty)[ok]), np.median(np.array(duty)[ok])))
    print("   F10.7 over the segments: min %.0f, median %.0f, max %.0f sfu" % (np.min(F[ok]), np.median(F[ok]), np.max(F[ok])))
    res = {}
    for k in kinds:
        y = S[k][ok]; x = F[ok]; c = np.polyfit(x, y, 1); r = y - np.polyval(c, x); res[k] = r
        print("   %-4s shift vs F10.7: correlation %+.3f | slope %+.3f uHz per 100 sfu | full range of fitted shift %.3f uHz | rms about the line %.4f uHz | sd of shift %.4f"
              % (k, np.corrcoef(x, y)[0, 1], c[0] * 100, abs(c[0]) * (x.max() - x.min()), r.std(), y.std()))
    dAB = S["A"][ok] - S["B"][ok]; noise_half = np.std(dAB) / np.sqrt(2)      # noise of one half (A or B), if equal
    rob = 1.4826 * np.median(np.abs(dAB - np.median(dAB))) / np.sqrt(2)
    cov = np.mean(res["A"] * res["B"])
    print("   independent halves (alternate radial orders): sd of (A - B)/sqrt2 %.4f uHz (robust %.4f) = measurement noise of one half; of the full set about %.4f (robust %.4f)"
          % (noise_half, rob, noise_half / np.sqrt(2), rob / np.sqrt(2)))
    print("   residuals about the F10.7 line: covariance of halves %+.5f uHz^2 -> common (solar or instrumental) residual sd %.4f uHz | correlation of the two halves' residuals %+.3f"
          % (cov, np.sqrt(max(cov, 0)), np.corrcoef(res["A"], res["B"])[0, 1]))
    print("   fraction of segments whose |A - B| exceeds 5 robust sd: %.3f" % np.mean(np.abs(dAB - np.median(dAB)) > 5 * rob * np.sqrt(2)))

if __name__ == "__main__":
    print("D23 FEASIBILITY | GOLF mean velocity 1996-04-11 to 2022-02-28, 20 s | cross-correlation of each segment's power spectrum with the mission mean, radial orders n = 17..25 (about 2.45 to 3.65 mHz)")
    for L in (72, 36, 144): run(L)
