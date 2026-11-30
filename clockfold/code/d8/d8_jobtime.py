import sys, time, numpy as np
sys.argv = ["fold_d8.py", "d8_series.npz", "runs/test", "0", "1", "1", "--dry"]
exec(open("fold_d8.py").read().split("if __name__")[0])
FL.golf_init()
import cProfile, pstats, io
it = ("F1d", 2); t0 = time.time(); pr = cProfile.Profile(); pr.enable(); _, r = job(it); pr.disable()
print(it, "total %.0f s" % (time.time() - t0), flush=True)
s = io.StringIO(); pstats.Stats(pr, stream=s).sort_stats("cumulative").print_stats(14); print(s.getvalue()[:2500])
