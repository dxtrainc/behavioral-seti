#!/usr/bin/env python3
"""D22 balanced max-T (the method of d18_balance.py / d20_balance.py). Each key has a null distribution of its catalogue
maximum from the 1,000 max-T realisations; maxima are put on a common scale b = (max z - median) / (90th pct - median);
the family statistic is the largest b over the six keys; threshold = the 10th largest of the 1,000 null family statistics."""
import numpy as np


def thresholds(per_stat, keys):
    cal = {}
    for k in keys:
        v = np.array([d[k] for d in per_stat], float); med, q90 = np.percentile(v, [50, 90]); cal[k] = (float(med), float(q90 - med))
    fs = np.array([max((d[k] - cal[k][0]) / cal[k][1] for k in keys) for d in per_stat]); thr = float(np.sort(fs)[-max(1, len(per_stat) // 100)])
    return cal, fs, thr, {k: cal[k][0] + thr * cal[k][1] for k in keys}
