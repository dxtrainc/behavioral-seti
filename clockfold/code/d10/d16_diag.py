"""DIAGNOSTIC (synthetic injections only): why did D10's single-channel telegraph go unrecovered? Compare the observed
statistic with 2,000 shift-null draws for (0) no injection, (1) a telegraph in channel a only, (2) the same telegraph in
both channels, opposite sign (a modulation of the RATIO that needs the two channels aligned)."""
import sys, os, numpy as np
sys.path.insert(0, os.path.expanduser("~/d10")); os.chdir(os.path.expanduser("~/d10")); sys.argv = ["d10.py"]
import d10
CH, _ = d10.channels()
def tele(n, eps, seed):
    rng = np.random.default_rng(seed); q = np.empty(n); s = 1.0; i = 0
    while i < n:
        L = max(1, int(rng.exponential(10.0))); q[i:i + L] = s; s = -s; i += L
    return 1 + eps * q
for a_nm, b_nm in (("LYA", "swics_o7to6"), ("ISS_emdx", "cme_rate")):
    A0, B0 = CH[a_nm], CH[b_nm]; n = len(A0)
    for label, fa, fb in (("none", 1, 1),) + tuple((lab, None, None) for lab in ("a-only", "both (ratio)")):
        for eps in ((0.0,) if label == "none" else (0.03, 0.3)):
            m = tele(n, eps, 7)
            A = A0 * (m if label != "none" else 1); B = B0 * ((1 / m) if label == "both (ratio)" else 1)
            ov = np.isfinite(A) & np.isfinite(B); ra, da = d10.prep(A[ov]); rb, db = d10.prep(B[ov])
            for form in ("ratio", "log-ratio"):
                f = d10.forms_pre(ra, da, rb, db)
                if form not in f: continue
                obs = d10.stat(f[form]); rng = np.random.default_rng(1); nb = len(rb)
                null = np.array([d10.stat(d10.forms_pre(ra, da, np.roll(rb, s), np.roll(db, s))[form]) for s in rng.integers(30, nb - 30, 2000)])
                print("%-10s/%-12s %-13s eps %-4s %-9s obs %+7.3f  null median %+7.3f (sd %.3f)  p %.4f" % (
                    a_nm, b_nm, label, eps, form, obs, np.median(null), null.std(), (1 + (null >= obs).sum()) / 2001), flush=True)
