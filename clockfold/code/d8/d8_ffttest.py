import sys, time, numpy as np
sys.argv = ["fold_d8.py", "d8_series.npz", "runs/test", "0", "1", "1", "--dry"]
exec(open("fold_d8.py").read().split("if __name__")[0])
import d8_foldlib_numpyfft as FN
FL.golf_init(); FN._G.update(FL._G)
v = series("F1v", 100); g = np.isfinite(v); t, y = FL.cleaned(T[g], v[g]); B = FL.phases(t, True); PH = FL.golf_phase_cached(t, True); s = np.isfinite(PH)
mx = 0
for c in ("carr", "eqS"):
    ks = FL.ks_for(c)
    for sc in FL.SC[:3]:
        t0 = time.time(); a = FN.spec_tests(y, B[c] * sc, ks); t1 = time.time(); b = FL.spec_tests(y, B[c] * sc, ks); t2 = time.time()
        mx = max(mx, np.max(np.abs(np.log10(a) - np.log10(b))))
    print(f"{c}: numpy {t1-t0:.2f} s, scipy {t2-t1:.2f} s per spec_tests", flush=True)
t0 = time.time(); a = dict(FN.pm_fold(y[s], PH[s], FN.KS_PM)); t1 = time.time(); b = dict(FL.pm_fold(y[s], PH[s], FL.KS_PM)); t2 = time.time()
mx = max(mx, max(abs(np.log10(a[k]) - np.log10(b[k])) for k in a))
print(f"pm_fold: numpy {t1-t0:.2f} s, scipy {t2-t1:.2f} s; max |dlog10 p| over all compared tests {mx:.2e}")
