#!/usr/bin/env python3
"""D20 balanced max-T (the method of d18_balance.py). Each key (stratum, side, k) has a null distribution of its
catalogue maximum from the 1,000 max-T realisations; maxima are put on a common scale b = (max z - median) / (90th pct -
median); the family statistic is the largest b over the family's keys; threshold = the 10th largest of the 1,000 null
family statistics. Families: K1, K2 (grey side, strata N1, N2), H1, H2 (other side; leads), C (stratum C, grey side; leads)."""
import numpy as np
FAMS = ("K1", "K2", "H1", "H2", "C")


def family_of(key):
    st, name = key.split("_", 1)
    if st == "3":
        return "C" if name[0] == "g" else None
    return ("K" if name[0] == "g" else "H") + st


def calibrate(per_stat):
    keys = sorted(k for k in per_stat[0] if k != "r" and family_of(k)); cal = {}
    for k in keys:
        v = np.array([d.get(k, np.nan) for d in per_stat], float); fin = np.isfinite(v)
        if fin.mean() < 0.9:
            continue
        med, q90 = np.percentile(v[fin], [50, 90])
        if q90 > med:
            cal[k] = (float(med), float(q90 - med))
    return cal


def fam_stats(per_stat, cal):
    out = {f: np.full(len(per_stat), -np.inf) for f in FAMS}
    for i, d in enumerate(per_stat):
        for k, (med, sc) in cal.items():
            v = d.get(k, np.nan)
            if v is not None and np.isfinite(v):
                f = family_of(k); out[f][i] = max(out[f][i], (v - med) / sc)
    return out


def thresholds(per_stat):
    cal = calibrate(per_stat); fs = fam_stats(per_stat, cal); n = len(per_stat)
    thr = {f: (float(np.sort(v)[-max(1, n // 100)]) if np.isfinite(v).mean() > 0.9 else None) for f, v in fs.items()}
    zthr = {k: (med + thr[family_of(k)] * sc) for k, (med, sc) in cal.items() if thr[family_of(k)] is not None}
    return cal, fs, thr, zthr
