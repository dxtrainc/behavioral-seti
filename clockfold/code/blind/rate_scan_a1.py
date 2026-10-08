#!/usr/bin/env python3
"""ROTATION-RATE SCAN (D11; RATE_SCAN_PREREG.txt + AMENDMENT 1: 5-robust-sigma clip per 27-d window, every series). Every frequency in a search's bit band, in two phase models:
  U  uniform: phase = f t. A rotation clock at ANY fixed (sidereal) rate, at any harmonic, is a fixed frequency; the U scan
     therefore covers every uniform-rate clock at once. Every line past the threshold is LISTED and classified.
  S  Earth-view synodic: phase = f (t + P delta(t)), delta(t) = true minus mean Carrington phase (rotations; the annual
     equation-of-centre wobble, +-0.0057 rot), for synodic periods P = 25.0 .. 35.0 d in steps of 1 d (phase error <= 0.03 rot
     at 18.75 c/d between grid points). A clock locked to rotation AS SEEN FROM EARTH at any rate in that range carries this
     wobble; a clock-free line does not.
  Controls (S): the same with delta shifted by NCTL random times (wrong annual phase).
Statistic as the clock pipelines: binned FFT (bin 1/(8 fmax), zero-padded x2, i.e. 2 points per resolution element 1/span),
power over the mean of local decoys at 5..60 resolution elements on both sides, p = (1 + r/n)^-n; tests on a 1-res grid.
Series and cleaning are the registered pipelines' own (disc16: orbital fit in 27-d windows, 1-d / 10-d detrend for f >= / <
1 c/d; radio: the pipeline's cleaned()).  Usage: rate_scan.py DATASET OUT.npz [--dry] [--nctl N]
DATASET: aia16 | hmi16 | norp:Q (Q = 0..3) | synth (engine test).  --dry: every sample's time is shifted by a random
offset per UT day before the scan (phase-coherent signals destroyed, lines kept per day)."""
import os, sys, math, numpy as np
A = sys.argv; DS, OUT = A[1], A[2]; DRY = "--dry" in A; NCTL = int(A[A.index("--nctl") + 1]) if "--nctl" in A else 20
H = os.path.expanduser("~"); sys.path.insert(0, f"{H}/radio")
from carrington import L0_deg
PGRID = np.arange(25.0, 35.01, 1.0); SPAN_MIN = None
def carr_phase(t):
    L0 = L0_deg(t); fr = (-L0 / 360.0) % 1.0; return fr + np.round(t / 27.2753 - fr)
def delta_of(t, phic):
    c = np.polyfit(t, phic, 1); return phic - np.polyval(c, t)                  # true minus mean phase (rotations)
def load():
    """-> list of (label, t, {branch: (t_b, y_b)}, fmin, fmax, notch kind, delta)"""
    if DS in ("aia16", "hmi16"):
        npz = f"{H}/sdo/comb1700_all.npz" if DS == "aia16" else f"{H}/sdo/combhmiM_all.npz"
        src = open(f"{H}/blind/fold_disc16_checks5_B3.py").read(); src = src[:src.index("allres = {c: [tests(c, s) for s in SC] for c in RATE}")]
        g = {"__name__": "rs"}; sys.argv = ["x", npz]; exec(compile(src, "disc16[defs]", "exec"), g)
        t, phic, Y = g["t"], g["phic"], g["Y"]; d = delta_of(t, phic)
        return [(DS, t, {"lo": (t, Y[10.0]), "hi": (t, Y[1.0])}, 1 / 3.5, 18.75, "orbit", d)]
    if DS.startswith("norp"):
        q = int(DS.split(":")[1]); sys.argv = ["fold_radio_aud.py", f"{H}/radio/norp1min.npz", "1"]
        import fold_radio_aud as R
        Z = np.load(f"{H}/radio/norp1min.npz"); t, v = Z[f"t{q}"], Z[f"v{q}"].astype(float)
        s = Z[f"s{q}"] if f"s{q}" in Z.files else np.zeros(len(t), int)
        t, v, s, y, _ = R.cleaned(t, v, s); d = delta_of(t, carr_phase(t))
        return [(DS, t, {"hi": (t, y)}, 24 / 8.0, 18.75, "day", d)]
    if DS == "synth":                                                           # engine test: noise + a U line + an S line
        rng = np.random.default_rng(1); t = np.sort(rng.uniform(0, 5700, 400000)); d = delta_of(t, carr_phase(t + 3650))
        y = rng.normal(0, 1, len(t)) + 0.02 * np.sin(2 * np.pi * 7.3 * t) + 0.02 * np.sin(2 * np.pi * 11.1 * (t + 28.0 * d))
        return [(DS, t, {"hi": (t, y), "lo": (t, y)}, 1 / 3.5, 18.75, "orbit", d)]
    raise SystemExit("unknown dataset")
def periodogram(tau, y, fmax, span):
    dt = 1.0 / (8 * fmax); i = np.floor((tau - tau.min()) / dt).astype(np.int64); n = int(i.max()) + 1
    S = np.bincount(i, weights=y, minlength=n); L = 1 << int(math.ceil(math.log2(2 * n)))
    P = np.abs(np.fft.rfft(S, n=L))**2 / len(y); f = np.arange(len(P)) / (L * dt); return f, P, (L * dt) / span
def ptests(f, P, ovs, fmin, fmax):
    """tests on a 1-res grid; decoys 5..60 res either side (ovs points per res)"""
    step = max(1, int(round(ovs))); c = np.concatenate([[0], np.cumsum(P)]); m = np.arange(len(P))
    def win(a, b):                                                              # sum of P[m+a .. m+b] clipped
        lo = np.clip(m + a, 0, len(P)); hi = np.clip(m + b + 1, 0, len(P)); return c[hi] - c[lo], hi - lo
    s1, n1 = win(-60 * step, -5 * step); s2, n2 = win(5 * step, 60 * step); nd = n1 + n2
    null = (s1 + s2) / np.maximum(nd, 1); r = P / np.maximum(null, 1e-300); nn = np.maximum(nd // step, 1).astype(float)
    sel = (f >= fmin) & (f <= fmax) & (np.arange(len(P)) % step == 0) & (nd > 40 * step)
    return f[sel], (1 + r[sel] / nn[sel]) ** (-nn[sel])
def notched(f, kind, span):
    if kind == "orbit":
        n = np.round(f * 0.99727); return (n >= 1) & (np.abs(f - n / 0.99727) < max(2.0 / span, 1.5 / 27.2753))
    a = np.abs(f - np.round(f)); b = np.abs(f - np.round(f * 0.99727) / 0.99727); return (np.minimum(a, b) < 2.5 / 27) & (f > 0.5)
def scan_one(t, y, d, fmin, fmax, kind, P_=None, dshift=None):
    span = t.max() - t.min()
    if dshift is None: dd = d
    else: ts = t + dshift; ts = np.where(ts > t.max(), ts - 365.2422 * np.ceil(dshift / 365.2422), ts); dd = np.interp(ts, t, d)
    tau = t if P_ is None else t + P_ * dd
    f, P, ovs = periodogram(tau, y, fmax, span); ft, pt = ptests(f, P, ovs, fmin, fmax); keep = ~notched(ft, kind, span)
    return ft[keep], pt[keep]
def clip(t, y):
    """AMENDMENT 1: drop samples beyond 5 robust sigma (1.4826 MAD) of the median, per fixed 27-d window"""
    w = np.floor((t - t.min()) / 27.0).astype(np.int64); keep = np.ones(len(y), bool)
    for u in np.unique(w):
        s = w == u; v = y[s]; med = np.median(v); mad = 1.4826 * np.median(np.abs(v - med))
        if mad > 0: keep[np.flatnonzero(s)[np.abs(v - med) > 5 * mad]] = False
    return keep
def dry_times(t):
    day = np.floor(t).astype(np.int64); u = np.random.default_rng(20261003).uniform(0, 1, day.max() - day.min() + 1)
    return t + u[day - day.min()] - 0.5
if __name__ == "__main__":
    out = {}
    for lab, t, br, fmin, fmax, kind, d in load():
        br = {k: (tb[m], yb[m]) for k, (tb, yb) in br.items() for m in [clip(tb, yb)]}
        print(f"{lab}: Amendment-1 clip kept " + ", ".join(f"{k} {len(v[0])}" for k, v in br.items()), flush=True)
        if DRY: br = {k: (dry_times(tb), yb) for k, (tb, yb) in br.items()}
        bands = {"lo": (fmin, 1.0 - 1e-9), "hi": (max(fmin, 1.0), fmax)} if "lo" in br else {"hi": (fmin, fmax)}
        rng = np.random.default_rng(77); shifts = rng.uniform(30, 335, NCTL)
        for b, (f0, f1) in bands.items():
            tb, yb = br[b]; db = np.interp(tb, t, d)
            fU, pU = scan_one(tb, yb, db, f0, f1, kind); out[f"U|{b}|f"], out[f"U|{b}|p"] = fU, pU
            for P_ in PGRID:
                fS, pS = scan_one(tb, yb, db, f0, f1, kind, P_); out[f"S{P_:.0f}|{b}|p"] = pS; out[f"S|{b}|f"] = fS
            for ci, sh in enumerate(shifts):                                    # controls at the Carrington period
                fC, pC = scan_one(tb, yb, db, f0, f1, kind, 27.2753, sh); out[f"C{ci}|{b}|p"] = pC
            print(f"{lab} {b}: {len(fU)} U tests, {len(PGRID)} x {len(fS)} S tests, {NCTL} controls; min p U {pU.min():.1e} "
                  f"S {min(out[f'S{P_:.0f}|{b}|p'].min() for P_ in PGRID):.1e}", flush=True)
    np.savez(OUT, **out); print("DONE", OUT)
