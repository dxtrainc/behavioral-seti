#!/usr/bin/env python3
"""D4 CLOCK-FREE reduction (no folding, no clock is computed): Parker Solar Probe FIELDS RFS L3 (HFR, LFR; auto-averages,
antenna pairs ch0 V1V2 and ch1 V3V4 = two versions) and Solar Orbiter RPW L3 survey flux (TNR, HFR; QUALITY_FLAG >= 2).
Per receiver: 8 log-spaced frequency bands over its range; per sample the mean of log10 flux over the band's channels;
then 60-s bin medians (>= 1 sample). Times = days since 2010-01-01 UTC. SolO also: 60-s mean spacecraft position (HCI, km).
-> ~/d4/red/<product>.npz: t, X (bins x bands [x versions]), edges, (pos).  Usage: reduce_d4.py PRODUCT [NPROC]"""
import os, sys, glob, numpy as np
os.environ.setdefault("OMP_NUM_THREADS", "1")
import cdflib
from multiprocessing import Pool
P = sys.argv[1]; NP = int(sys.argv[2]) if len(sys.argv) > 2 else 16
D = os.path.expanduser("~/d4"); OUT = f"{D}/red"; os.makedirs(OUT, exist_ok=True)
E2010 = np.datetime64("2010-01-01T00:00:00", "ns")
RANGE = {"psp_fld_l3_rfs_lfr": (1.05e4, 1.69e6), "psp_fld_l3_rfs_hfr": (1.27e6, 1.92e7),
         "solo_l3_rpw-tnr-surv": (3.99e3, 9.79e5), "solo_l3_rpw-hfr-surv": (4.25e5, 1.633e7)}
EDGES = np.logspace(np.log10(RANGE[P][0]) - 1e-3, np.log10(RANGE[P][1]) + 1e-3, 9)
def days(ep): return (cdflib.cdfepoch.to_datetime(ep).astype("datetime64[ns]") - E2010).astype(np.float64) / 86400e9
def bands(logx, fr):
    out = np.full((logx.shape[0], 8), np.nan)
    for b in range(8):
        m = (fr >= EDGES[b]) & (fr < EDGES[b + 1])
        if m.any():
            with np.errstate(all="ignore"): out[:, b] = np.nanmean(logx[:, m], 1)
    return out
def bin60(t, Y):
    k = np.floor(t * 1440).astype(np.int64); u, inv = np.unique(k, return_inverse=True); out = np.full((len(u),) + Y.shape[1:], np.nan)
    o = np.argsort(inv, kind="stable"); inv_s = inv[o]; Ys = Y[o]; cut = np.flatnonzero(np.diff(inv_s)) + 1
    for i, blk in enumerate(np.split(Ys, cut)):
        with np.errstate(all="ignore"): out[i] = np.nanmedian(blk, 0)
    return (u + 0.5) / 1440, out
def one(f):
    try:
        c = cdflib.CDF(f)
        if P.startswith("psp"):
            rx = "lfr" if "lfr" in P else "hfr"; vs = []; tt = None
            for ch in ("ch0_V1V2", "ch1_V3V4"):
                base = f"psp_fld_l3_rfs_{rx}_auto_averages_{ch}"; ep = c.varget(f"epoch_{rx}_auto_averages_{ch}")
                if ep is None or len(ep) == 0: vs.append(None); continue
                x = np.asarray(c.varget(base + "_flux"), float); fr = np.asarray(c.varget(f"frequency_{rx}_auto_averages_{ch}"), float)
                fr = np.nanmedian(fr, 0) if fr.ndim == 2 else fr; x[~(x > 0)] = np.nan
                t, Y = bin60(days(ep), bands(np.log10(x), fr)); vs.append((t, Y))
            ts = [v[0] for v in vs if v is not None]
            if not ts: return None
            tu = np.unique(np.concatenate(ts)); X = np.full((len(tu), 8, 2), np.nan)
            for j, v in enumerate(vs):
                if v is not None: X[np.searchsorted(tu, v[0]), :, j] = v[1]
            return tu, X, None
        q = np.asarray(c.varget("QUALITY_FLAG")); ok = q >= 2
        if not ok.any(): return None
        x = np.asarray(c.varget("PSD_FLUX"), float)[ok]; fr = np.asarray(c.varget("FREQUENCY"), float).ravel(); x[~(x > 0)] = np.nan
        t = days(c.varget("Epoch"))[ok]; pos = np.asarray(c.varget("SC_POS_HCI"), float)[ok]
        tb, Y = bin60(t, bands(np.log10(x), fr)); _, Pb = bin60(t, pos)
        return tb, Y, Pb
    except Exception as e:
        print(f"FAIL {os.path.basename(f)}: {e}", flush=True); return None
if __name__ == "__main__":
    fs = sorted(glob.glob(f"{D}/raw/**/{P}*.cdf", recursive=True)); print(f"{P}: {len(fs)} files; bands (Hz) {np.round(EDGES).astype(int).tolist()}", flush=True)
    with Pool(NP) as pool: R = [r for r in pool.imap(one, fs, chunksize=4) if r is not None]
    t = np.concatenate([r[0] for r in R]); X = np.concatenate([r[1] for r in R]); o = np.argsort(t, kind="stable"); t, X = t[o], X[o]
    keep = np.concatenate([[True], np.diff(t) > 1e-9]); t, X = t[keep], X[keep]
    extra = {}
    if R[0][2] is not None: Pp = np.concatenate([r[2] for r in R])[o][keep]; extra["pos_hci_km"] = Pp
    np.savez(f"{OUT}/{P}.npz", t=t, X=X.astype(np.float32), edges=EDGES, **extra)
    fin = np.isfinite(X).mean(0)
    print(f"{P}: {len(R)} days, {len(t)} minutes, {t[0]:.2f}..{t[-1]:.2f} d since 2010; finite fraction per band {np.round(np.ravel(fin), 2).tolist()}", flush=True)
