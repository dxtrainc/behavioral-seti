# D23 shared definitions (draft). Scored series S = (A + B)/2, noise-only control series D = (A - B)/2,
# where A and B are the shifts measured from alternate radial orders in 36-day GOLF segments.
import numpy as np, os
OUT = os.path.expanduser("~/d23"); L = 36.0
T_RED1, T_BLUE2 = 2450989.5, 2452596.5          # 1998-06-25 (SOHO lost; GOLF resumed in the red wing), 2002-11-18 (back to the blue wing)
FAM = {  # period windows in days
 "candidate":            [(197.0, 336.0), (394.0, 440.0)],
 "lead_short":           [(80.0, 197.0)],       # rotation alias (93-150 d), Rieger-type (140-175 d), half year
 "lead_annual":          [(336.0, 394.0)],
 "lead_1p3yr":           [(440.0, 548.0)],
 "lead_qbo":             [(548.0, 1461.0)],
}
def load():
    z = np.load(os.path.join(OUT, "shifts_36.npz")); ok = np.isfinite(z["s_A"]) & np.isfinite(z["s_B"]) & np.isfinite(z["f107"])
    return z["tmid"][ok], z["f107"][ok], z["s_A"][ok], z["s_B"][ok]
def design(t, F):
    x = (F - 100.0) / 100.0; tt = (t - t.mean()) / 3652.5
    return np.column_stack([np.ones(len(t)), x, x * x, tt, (t >= T_RED1) & (t < T_BLUE2), t >= T_BLUE2]).astype(float)
def resid(y, X):
    b = np.linalg.lstsq(X, y, rcond=None)[0]; return y - X @ b
def freqs(t, over=4):
    T = t.max() - t.min() + L; f = np.arange(1, int(over * T / 72.0) + 1) / (over * T); return f[(1 / f >= 80.0) & (1 / f <= 1461.0)]
def basis(t, f):
    ph = 2 * np.pi * np.outer(f, t - t.min()); return np.cos(ph), np.sin(ph)
def pgram(r, C, S_):
    # normalised least-squares-like periodogram (classical, mean already removed by the regression): power / variance
    r = r - r.mean(); v = r.var(); n = len(r)
    return ((C @ r) ** 2 + (S_ @ r) ** 2) / (n * v)
def masks(f):
    P = 1 / f; return {k: np.any([(P >= a) & (P < b) for a, b in w], axis=0) for k, w in FAM.items()}
# ---- added for the driver (2026-12-22, before sealing) ----
def sn_means(t):
    # segment means of the daily international sunspot number, from the frozen GFZ table (days since 1932-01-01 -> JD)
    a = np.loadtxt(os.path.join(OUT, "data/gfz_kp_ap_sn_f107.txt"), comments="#", usecols=(4, 24)); jd = 2426707.5 + a[:, 0]; ok = a[:, 1] >= 0
    return np.array([a[ok & (jd >= x - L / 2) & (jd < x + L / 2), 1].mean() for x in t])
def null_sets(D, X, C, S_, base=0):
    # the registered control realisations: 200 to standardise, 1,000 for thresholds, 1,000 for gate G1
    # base 0 = GOLF (primary), 20 = VIRGO green, 30 = GOLF minus VIRGO
    n = len(D); st = lambda y: pgram(resid(y, X), C, S_)
    rng = np.random.default_rng([23, base + 1]); mu = np.array([st(D * rng.choice([-1, 1], n)) for _ in range(200)]).mean(0)
    rng = np.random.default_rng([23, base + 2]); Z = np.array([st(D * rng.choice([-1, 1], n)) for _ in range(1000)]) / mu
    rng = np.random.default_rng([23, base + 3]); Z1 = np.array([st(D * rng.choice([-1, 1], n)) for _ in range(1000)]) / mu
    return mu, Z, Z1
def load_virgo():
    # VIRGO SPM green shifts on the segments used for GOLF; every one of them must be present
    z = np.load(os.path.join(OUT, "shifts_36.npz")); ok = np.isfinite(z["s_A"]) & np.isfinite(z["s_B"]) & np.isfinite(z["f107"])
    v = np.load(os.path.join(OUT, "shifts_virgo_36.npz")); A, B = v["GREEN_A"][ok], v["GREEN_B"][ok]
    assert np.all(np.isfinite(A) & np.isfinite(B)); return A, B
def cplx(r, C, S_):
    r = r - r.mean(); return C @ r + 1j * (S_ @ r)
def index_ratio(v, t, C, S_, j):
    # power of an activity index at frequency j over the median power 4 to 20 frequency steps away on both sides
    tt = (t - t.mean()) / 3652.5; r = resid(v, np.column_stack([np.ones(len(t)), tt])); p = np.abs(cplx(r, C, S_)) ** 2
    k = np.arange(len(p)); nb = (np.abs(k - j) >= 4) & (np.abs(k - j) <= 20); return p[j] / np.median(p[nb])
