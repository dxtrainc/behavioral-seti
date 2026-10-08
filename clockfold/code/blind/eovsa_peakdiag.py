"""Amendment 3 (peak-frequency rule) on the EOVSA Part R masked tests (REAL data, q2_2019): the per-series decoy ratios
summed over all 169 series (band set 'all', as Part R), on a fine scale scan around the true harmonic; masking lines
from the 40 wrong clocks (p < 1e-4 within 2/span). Incoherent sum: the signal power ratio r is the summed excess
(sum of ratios minus the number of series), sigma = 0.276/sqrt(r).  Usage: eovsa_peakdiag.py REDDIR clock,k;clock,k"""
import os, sys, math, numpy as np
from scipy.stats import gamma as gdist
RD, ITEMS = sys.argv[1], sys.argv[2]
sys.argv = ["wobble.py", RD, "C", "16"]; sys.path.insert(0, os.path.expanduser("~/eovsa"))
exec(open(os.path.expanduser("~/eovsa/wobble.py")).read().split('if __name__ == "__main__":')[0])
sys.argv = ["eovsa_scale.py", RD, os.path.expanduser("~/radio/red"), "R"]; import eovsa_scale as E
D = load(); T = D["T"]; L0 = L0_deg(T); frac = (-L0 / 360) % 1; phic = frac + np.round(T / 27.2753 - frac)
BASE = {"carr": phic, "eq": phic + (E.W_EQ - E.W_CARR) * T / 360.0, "core": phic + (E.W_CORE - E.W_CARR) * T / 360.0,
        "carrS": T * E.RATE["carrS"], "eqS": T * E.RATE["eqS"], "coreS": T * E.RATE["coreS"]}
Y = detrend_quad(T, D["R"], D["SEG"]); NSER = len(D["BAND"]); SPAN = T.max() - T.min()
rng = np.random.default_rng(11); SC = 1 + rng.choice([-1, 1], 40) * rng.uniform(0.015, 0.025, 40)
def summed(c, k, scs):
    tot = np.zeros(len(scs)); n = np.zeros(len(scs))
    for s in range(NSER):
        m = D["SID"] == s; r = np.asarray(E.r_series((Y[m], BASE[c][m], np.array([k]), np.asarray(scs))), float).reshape(len(scs), -1)[:, 0]
        ok = np.isfinite(r); tot[ok] += r[ok]; n[ok] += 1
    return tot, n
for item in ITEMS.split(";"):
    c0, k0 = item.split(","); k0 = int(k0); f0 = k0 * E.RATE[c0]
    t0, n0 = summed(c0, k0, [1.0]); p0 = gdist.sf(t0[0], n0[0])
    print(f"== {c0} k={k0} ({24/f0:.3f} h): summed ratio {t0[0]:.1f} over {int(n0[0])} series, p {p0:.1e}; 1 res = {1/SPAN:.4f} c/d", flush=True)
    DL = []
    for c in BASE:
        for si, sc in enumerate(SC):
            kc = int(round(f0 / (E.RATE[c] * sc)))
            for k in (kc - 1, kc, kc + 1):
                f = k * sc * E.RATE[c]
                if k > 0 and abs(f - f0) < 2.0 / SPAN:
                    tt, nn = summed(c, k, [sc]); p = gdist.sf(tt[0], nn[0])
                    if p < 1e-4: DL.append((f - f0) * SPAN); print(f"   masking line: {c:5s} wrong #{si+1:2d} (x{sc:.4f}) k'={k} offset {(f-f0)*SPAN:+.3f} res  p {p:.1e}", flush=True)
    dg = np.arange(-1.0, 1.0001, 0.01); tt, nn = summed(c0, k0, 1 + dg / (SPAN * f0)); i = int(np.argmax(tt - nn))
    di = 0.5 * (tt[i-1] - tt[i+1]) / (tt[i-1] - 2 * tt[i] + tt[i+1]) if 0 < i < len(dg) - 1 else 0.0; dh = dg[i] + 0.01 * di
    r = max(t0[0] - n0[0], 1e-9); sig = 0.276 / math.sqrt(r); near = abs(dh) <= 3 * sig; far = all(abs(dh - d) >= 4 * sig for d in DL)
    print(f"   fine scan: peak at {dh:+.4f} res (summed excess there {tt[i]-nn[i]:.1f}, at 0: {t0[0]-n0[0]:.1f})", flush=True)
    print(f"   AMENDMENT 3: {'PEAK CANDIDATE' if near and far else 'not a candidate'} (r {r:.1f}, sigma {sig:.3f} res; |d_hat| {abs(dh):.3f} {'<=' if near else '>'} 3 sigma; "
          f"nearest line {min([abs(dh - d) for d in DL] or [float('inf')]):.3f} res {'>=' if far else '<'} 4 sigma)", flush=True)
