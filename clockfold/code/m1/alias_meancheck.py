"""alias_meancheck.py SCRIPT SER JSON -- refold the most significant exposed true-clock tests with y and y - mean (post-hoc)."""
import sys, os, json, importlib.util, numpy as np
script, ser, js = sys.argv[1:4]; js = os.path.abspath(js)
os.chdir(os.path.dirname(os.path.abspath(os.path.expanduser(script)))); sys.argv = ["x", ser, "/dev/null", "--nproc", "1"]
spec = importlib.util.spec_from_file_location("m", os.path.basename(script)); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
rows = [r for r in json.load(open(js))["rows"] if r["si"] == 0]
ex = sorted([(p, r["q"], r["clock"], r["branch"], k) for r in rows for k, p in r["data_at_exposed"]])[:8]
for p, q, c, b, k in ex:
    s, ver = m.VERS[q]; br = m.pipeline(m.R[:, s], ver); ii, y = br[b]; ph = m.BASE[c][ii]; M = m.M_for(c); kk = np.array([k])
    z = abs(y.sum()) / np.sqrt((y**2).sum())
    print(f"{m.NAMES[s]} {ver} {c} k={k}: p(y) {m.spec_tests(y, ph, kk, M)[0]:.1e}  p(y-mean) {m.spec_tests(y - y.mean(), ph, kk, M)[0]:.1e}  "
          f"window p {m.spec_tests(np.ones_like(y), ph, kk, M)[0]:.1e}  z_mean {z:.0f}", flush=True)
