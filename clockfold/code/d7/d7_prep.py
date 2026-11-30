#!/usr/bin/env python3
"""D7 real-data preparation (D7_AMENDMENT3 (1)-(3), sealed 90865256). One SEGMENT at a time, over its own bins and minutes:
 minutes: channel present (A: FLAGS bit 0 clear; B: bit 1 clear), SC_FLAGS = 0, every segment bin good (irr > 0, BIN_FLAGS 0);
 y = log10 irradiance; per minute, the median of y over the segment's bins removed; per bin, a quadratic in time fitted per UT day
 to that day's used minutes and removed (days with < 60 used minutes dropped); per bin, values beyond 5 robust sigma (1.4826 MAD)
 of the bin's median within each 27-d window removed (set to 0 after scaling: no contribution); per bin, division by its robust
 sigma over the segment. The p-mode 1-h running mean is applied by the fold engine to the despread series (Amendment 3 (2)).
Writes OUT/: t.npy (days since 2010-01-01 UTC, from YYYYDOY + SOD), Yu.npy (T x nbins float16, the segment's bins in wavelength
order), used.npy (5200 mask), base_<clock>.npy (six rotation clocks, ERRATUM_CLOCKS_PREREG: phic from carrington.L0_deg, as
EOVSA kf_prep_d1), psi.npy / pok.npy (GOLF p-mode clock, Test 20 golf_full), psi_dry.npy / pok_dry.npy (GOLF shifted -1000.3 d,
Amendment 3 (3)), prep_log.json. Clock phases are computed AFTER the cleaning and never enter it.
Usage: d7_prep.py SEG(A|B) OUT [--data DIR] [--from YYYY-MM-DD] [--to YYYY-MM-DD] [--workers N]"""
import os, sys, glob, json, time, datetime as dt, numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import d7_evs
def arg(n, d): return sys.argv[sys.argv.index(n) + 1] if n in sys.argv else d
SEG, OUT = sys.argv[1], sys.argv[2]; DATA = arg("--data", os.path.expanduser("~/d7/data")); NW = int(arg("--workers", 24))
SEGF = arg("--segments", os.path.expanduser("~/d7/d7_segments.npz"))
D0 = dt.date.fromisoformat(arg("--from", "2010-04-30")); D1 = dt.date.fromisoformat(arg("--to", "2014-05-26" if SEG == "A" else "2026-11-17"))
BIT = {"A": 1, "B": 2}[SEG]; MINDAY, CLIP, WIN, DSHIFT = 60, 5.0, 27.0, -1000.3
Sg = np.load(SEGF); LAM = Sg["lam"]; USED = Sg[f"used{SEG}"]; UI = np.flatnonzero(USED); NB = len(UI)
EPOCH = dt.date(2010, 1, 1)
# SENSITIVITY INJECTION (D7_PREREG SENSITIVITY; never in the registered run): --inject KEYS,IDX,CLOCK,K,AMP,PHASE multiplies the RAW
# irradiance of the segment's bins by (1 + AMP * W_key(bin) * on(t)) BEFORE all cleaning, on(t) = 1 where
# sin(2 pi (K * phase(t) + PHASE)) > 0: phase = true Carrington phase (CLOCK carr) or GOLF psi / K (CLOCK pmode, K = 4).
INJ = arg("--inject", "")
if INJ:
    _kf, _ki, ICLK, _k, _a, _ph = INJ.split(","); IKEY, IK, IAMP, IPH = int(_ki), float(_k), float(_a), float(_ph)
    IW = np.load(_kf)["W"][IKEY][UI].astype(np.float64)
    sys.path.insert(0, os.path.expanduser("~/radio"))
    if ICLK == "carr":
        from carrington import L0_deg
    else:
        _argv = sys.argv; sys.argv = ["fold_norp_pmode.py", os.path.expanduser("~/radio/red"), "1"]; import fold_norp_pmode as _F; sys.argv = _argv
        ITG, IPHM, _ = _F.golf_full("MEAN")
def _on(t):
    if ICLK == "carr":
        L0 = L0_deg(t); fr = (-L0 / 360) % 1; ph = IK * (fr + np.round(t / 27.2753 - fr))
    else:
        ph = np.interp(t, ITG, IPHM) / IK
    return (np.sin(2 * np.pi * (ph + IPH)) > 0).astype(np.float64)
def day(f):
    """one day file -> (t, residual (n, NB) float32 or None, counts)"""
    z = d7_evs.read_evs(f); n0 = len(z["tai"])
    if not np.allclose(z["lam"], LAM, atol=1e-4): raise ValueError(f"wavelength grid differs in {f}")
    ch = (z["flags"] & BIT) == 0; sc = z["sc_clear"]; gd = z["good"][:, UI].all(1); sel = ch & sc & gd
    # data-validity guard (2026-11-23): a minute's time must lie in its file's own UT day and be later than the previous kept minute
    dd0 = np.array([(dt.date(int(v) // 1000, 1, 1) + dt.timedelta(days=int(v) % 1000 - 1) - EPOCH).days for v in z["yyyydoy"]]) if n0 else np.zeros(0)
    tt0 = dd0 + z["sod"] / 86400.0; base = os.path.basename(f); fday = (dt.date(int(base[8:12]), 1, 1) + dt.timedelta(days=int(base[12:15]) - 1) - EPOCH).days
    okt = (tt0 >= fday) & (tt0 < fday + 1); idx = np.flatnonzero(sel & okt); keep = np.zeros(n0, bool); last = -np.inf
    for i in idx:
        if tt0[i] > last: keep[i] = True; last = tt0[i]
    bad_time = int((sel & ~keep).sum()); sel = keep
    c = dict(minutes=n0, channel_off=int((~ch).sum()), sc_flagged=int((ch & ~sc).sum()), bad_bins=int((ch & sc & ~gd).sum()), bad_time=bad_time, used=int(sel.sum()))
    if sel.sum() < MINDAY: c["day_dropped"] = 1; return None, None, c
    yd = z["yyyydoy"][sel]; d0 = np.array([(dt.date(int(v) // 1000, 1, 1) + dt.timedelta(days=int(v) % 1000 - 1) - EPOCH).days for v in np.unique(yd)])
    dd = dict(zip(np.unique(yd), d0)); t = np.array([dd[v] for v in yd], float) + z["sod"][sel] / 86400.0
    irr = z["irr"][sel][:, UI].astype(np.float64)
    if INJ: irr *= 1.0 + IAMP * np.outer(_on(t), IW)                                          # injection BEFORE all cleaning
    y = np.log10(irr); y -= np.median(y, axis=1, keepdims=True)
    tau = (t - t.mean()) * 24.0; X = np.stack([np.ones_like(tau), tau, tau * tau], 1)              # quadratic per UT day
    y -= X @ np.linalg.lstsq(X, y, rcond=None)[0]; c["day_dropped"] = 0
    return t, y.astype(np.float32), c
def clip_rows(args):
    """rows [b0, b1) of R (NB x T): 27-d window clip, robust sigma, scaling; returns per-row (sigma, clipped fraction)"""
    b0, b1, T, path, tpath = args
    R = np.lib.format.open_memmap(path, mode="r+"); t = np.load(tpath); w = np.floor(t / WIN).astype(np.int64)
    edges = np.flatnonzero(np.diff(w)) + 1; seg = np.split(np.arange(T), edges); out = []
    for b in range(b0, b1):
        r = np.array(R[b, :T], np.float64); bad = np.zeros(T, bool)
        for ix in seg:
            v = r[ix]; m = np.median(v); s = 1.4826 * np.median(np.abs(v - m)); bad[ix] = np.abs(v - m) > CLIP * max(s, 1e-12)
        g = ~bad; m = np.median(r[g]); sg = 1.4826 * np.median(np.abs(r[g] - m))
        R[b, :T] = np.where(g, (r - m) / max(sg, 1e-12), 0.0).astype(np.float32); out.append((sg, bad.mean()))
    R.flush(); return out
if __name__ == "__main__":
    t0 = time.time(); os.makedirs(OUT, exist_ok=True)
    files = []
    d = D0
    while d <= D1:
        fs = glob.glob(f"{DATA}/{d.year}/{d.timetuple().tm_yday:03d}/EVS_L2B_*.fit.gz"); files += sorted(fs); d += dt.timedelta(days=1)
    TMAX = len(files) * 1440; RP = f"{OUT}/_resid.npy"
    R = np.lib.format.open_memmap(RP, mode="w+", dtype=np.float32, shape=(NB, TMAX)); T = 0; TT = []; C = {}
    with Pool(NW) as pool:
        for i, (t, y, c) in enumerate(pool.imap(day, files, chunksize=2)):
            for k, v in c.items(): C[k] = C.get(k, 0) + v
            if t is not None: R[:, T:T + len(t)] = y.T; TT.append(t); T += len(t)
            if (i + 1) % 200 == 0: print(f"  {i + 1}/{len(files)} days, {T} minutes, {time.time() - t0:.0f} s", flush=True)
    R.flush(); del R; t = np.concatenate(TT); assert np.all(np.diff(t) > 0), "times not increasing"
    np.save(f"{OUT}/t.npy", t); print(f"pass 1: {len(files)} files, {T} minutes kept, {C}, {time.time() - t0:.0f} s", flush=True)
    blk = [(b, min(NB, b + 16), T, RP, f"{OUT}/t.npy") for b in range(0, NB, 16)]
    with Pool(NW) as pool: st = [x for part in pool.map(clip_rows, blk) for x in part]
    sig = np.array([s for s, _ in st]); cf = np.array([f for _, f in st]); print(f"pass 2: clip fraction median {np.median(cf):.4%} (max {cf.max():.3%}); "
          f"sigma median {np.median(sig):.3e}, {time.time() - t0:.0f} s", flush=True)
    R = np.lib.format.open_memmap(RP, mode="r"); Y = np.lib.format.open_memmap(f"{OUT}/Yu.npy", mode="w+", dtype=np.float16, shape=(T, NB))
    for a in range(0, T, 65536): Y[a:a + 65536] = np.asarray(R[:, a:min(T, a + 65536)]).T.astype(np.float16)
    Y.flush(); del Y, R; os.remove(RP); np.save(f"{OUT}/used.npy", USED)
    sys.path.insert(0, os.path.expanduser("~/radio")); import clocks_true as CT; from carrington import L0_deg
    L0 = L0_deg(t); fr = (-L0 / 360) % 1; phic = fr + np.round(t / 27.2753 - fr); B = CT.bases(t, phic - phic[0])
    for c in ("carr", "eq", "core", "carrS", "eqS", "coreS"): np.save(f"{OUT}/base_{c}.npy", B[c])
    argv = sys.argv; sys.argv = ["fold_norp_pmode.py", os.path.expanduser("~/radio/red"), "1"]; import fold_norp_pmode as F; sys.argv = argv
    tg, phm, gm = F.golf_full("MEAN"); _, _, g1 = F.golf_full("PM1"); _, _, g2 = F.golf_full("PM2"); gp = gm | g1 | g2
    for suf, sh in (("", 0.0), ("_dry", DSHIFT)):
        ts = t + sh; idx = np.clip(np.round((ts - tg[0]) * 86400 / F.DTG).astype(np.int64), 0, len(tg) - 1)
        np.save(f"{OUT}/psi{suf}.npy", np.interp(ts, tg, phm)); np.save(f"{OUT}/pok{suf}.npy", (ts >= tg[0]) & (ts <= tg[-1]) & ~gp[idx])
    pok = np.load(f"{OUT}/pok.npy")
    log = dict(inject=INJ, segment=SEG, from_=str(D0), to=str(D1), files=len(files), counts=C, minutes_kept=int(T), bins=int(NB), clip_median=float(np.median(cf)),
               clip_max=float(cf.max()), sigma_median=float(np.median(sig)), pmode_valid=float(pok.mean()), pmode_dry_valid=float(np.load(f"{OUT}/pok_dry.npy").mean()),
               seconds=time.time() - t0, done=time.strftime("%F %T"))
    json.dump(log, open(f"{OUT}/prep_log.json", "w"), indent=1); np.save(f"{OUT}/sigma.npy", sig); np.save(f"{OUT}/clipfrac.npy", cf)
    print(f"DONE segment {SEG}: {T} minutes x {NB} bins; p-mode clock valid {pok.mean():.3f}; {time.time() - t0:.0f} s", flush=True)
