import sys, os, numpy as np
sys.argv = ["x", os.path.expanduser("~/d13/series_full"), "/dev/null", "1"]
exec(open(os.path.expanduser("~/d13/d13_inject.py")).read().split('if __name__ == "__main__":')[0])
def cmp(name, a, b):
    m = np.isfinite(a) | np.isfinite(b); same_nan = np.array_equal(np.isfinite(a), np.isfinite(b))
    print(f"{name:14s} nan-pattern equal {same_nan}  max|diff| {np.nanmax(np.abs(a - b)):.3e}  scale {np.nanmedian(np.abs(b)):.3e}")
cmp("vel line", vel_series("line", "carr", 1000, 0.0, 0.0), CV[JV])
cmp("vel group", vel_series("group", "carr", 1000, 0.0, 0.0), gm_mmap(FE2, FV))
sys.path.insert(0, os.path.expanduser("~/d8")); sys.argv = ["x", os.path.expanduser("~/d13/series_full"), "/tmp/x", "0", "1", "1"]
import fold_d13 as FD13
cmp("vel alpha", vel_series("alpha", "carr", 1000, 0.0, 0.0), FD13.series("F3alpha", 0))
cmp("dep line", dep_series("line", "carr", 1000, 0.0, 0.0), CD[JD])
cmp("dep group", dep_series("group", "carr", 1000, 0.0, 0.0), FD13.series("F2d", "Fe II"))
cmp("dep contrast", dep_series("contrast", "carr", 1000, 0.0, 0.0), FD13.series("F2cd", "Fe I - Fe II"))
y = vel_series("line", "carr", 1000, 3.0, 0.3); print("vel line A=3 m/s: injected minus original, median |.| %.3f m/s" % np.nanmedian(np.abs(y - CV[JV])))
y = dep_series("line", "carr", 1000, 1e-3, 0.3); print("dep line A=1e-3: median |change| %.2e (line median depth %.3f)" % (np.nanmedian(np.abs(y - CD[JD])), MR[JD]))
