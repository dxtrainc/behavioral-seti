"""Throughput vs concurrency: K processes each run 30 rotation spec_tests + 3 pm_folds on a real series; report items/hour."""
import sys, time, numpy as np, multiprocessing as mp
sys.argv = ["fold_d8.py", "d8_series.npz", "runs/test", "0", "1", "1", "--dry"]
exec(open("fold_d8.py").read().split("if __name__")[0])
FL.golf_init()
v = series("F1v", 100); g = np.isfinite(v); t, y = FL.cleaned(T[g], v[g]); B = FL.phases(t, True); PH = FL.golf_phase_cached(t, True); s = np.isfinite(PH)
ks = FL.ks_for("carr")
def work(_):
    t0 = time.time()
    for i in range(30): FL.spec_tests(y, B["carr"] * FL.SC[i % 41], ks)
    t1 = time.time()
    for i in range(3): FL.pm_fold(y[s], PH[s] * (1 + FL.DELTAS[i]), FL.KS_PM)
    return t1 - t0, time.time() - t1
for K in (8, 16, 24, 32, 48):
    with mp.Pool(K) as p: r = p.map(work, range(K))
    rot = np.mean([a for a, b in r]) / 30; pm = np.mean([b for a, b in r]) / 3
    item = 246 * rot + 41 * pm
    print(f"K={K:3d}: spec_tests {rot:.3f} s, pm_fold {pm:.2f} s -> ~{item:.0f} s per item, throughput {K * 3600 / item:.0f} items/h", flush=True)
