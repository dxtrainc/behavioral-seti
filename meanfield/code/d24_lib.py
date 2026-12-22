# D24 shared definitions (draft). Strictly periodic line in the Sun's daily mean magnetic field (WSO), outside the
# rotation bands, against surrogates in which blocks of about a year are given random signs.
import numpy as np, os, re
from scipy.ndimage import median_filter, uniform_filter1d
OUT = os.path.expanduser("~/d24"); OVER = 4; HALF = 200       # oversampling; half-width (bins) of the local median
YEAR = 365.2422
LEAD_ROT = [(24.0, 31.0), (12.0, 15.5), (8.0, 10.34)]        # synodic rotation and its 2nd and 3rd harmonics (days)
PMIN, PMAX = 2.1, 120.0                                   # 2.0-2.1 d (the sampling limit) is a lead window of its own
def load():
    jd, v = [], []
    for line in open(os.path.join(OUT, "data/MF_timeseries.txt"), errors="replace"):
        m = re.match(r"\s*(\d{4}):(\d{2}):(\d{2})_\d+h\s+(-?\d+)\s*$", line)
        if m:
            y, mo, d = int(m.group(1)), int(m.group(2)), int(m.group(3)); a = (14 - mo) // 12; yy = y + 4800 - a; mm = mo + 12 * a - 3
            jd.append(d + (153 * mm + 2) // 5 + 365 * yy + yy // 4 - yy // 100 + yy // 400 - 32045); v.append(float(m.group(4)))
    jd = np.array(jd); v = np.array(v); n = int(jd.max() - jd.min()) + 1; x = np.full(n, np.nan); x[(jd - jd.min()).astype(int)] = v
    return int(jd.min()), x                       # first Julian day number, daily series in microtesla with NaN for missing days
def detrend(x):
    # subtract the running mean over 365 days of the available values; missing days become zero
    ok = np.isfinite(x); s = uniform_filter1d(np.where(ok, x, 0.0), 365, mode="constant"); c = uniform_filter1d(ok.astype(float), 365, mode="constant")
    y = np.where(ok, x - s / np.maximum(c, 1e-9), 0.0); return y, ok
def grid(n):
    f = np.fft.rfftfreq(OVER * n, 1.0); return f            # cycles per day
def zspec(y, n):
    P = np.abs(np.fft.rfft(y, OVER * n)) ** 2; med = median_filter(P, size=2 * HALF + 1, mode="nearest"); return P / (med / np.log(2))
def families(f, n):
    P = np.where(f > 0, 1 / np.maximum(f, 1e-12), np.inf); band = (P >= PMIN) & (P <= PMAX)
    rot = np.any([(P >= a) & (P <= b) for a, b in LEAD_ROT], axis=0)
    res = 1.0 / n                                           # one resolution element in cycles per day
    cal = np.zeros(len(f), bool)
    for base in (1 / YEAR, 1 / 7.0):                        # integer multiples of one cycle per year and per week
        k = np.round(f / base); cal |= (k >= 1) & (np.abs(f - k * base) <= 1.5 * res)
    return {"candidate": band & ~rot & ~cal, "lead_rotation": band & rot & ~cal, "lead_calendar": band & cal, "lead_nyquist": (P >= 2.0) & (P < PMIN)}
def surrogate(x, rng):
    # blocks of 240 to 480 days, each with a random sign; applied to the detrended series
    n = len(x); s = np.empty(n); i = 0
    while i < n:
        L = int(rng.integers(240, 481)); s[i:i + L] = rng.choice([-1.0, 1.0]); i += L
    return s
