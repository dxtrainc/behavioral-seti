"""alias_wrongcheck.py SCRIPT SER OUT.json -- post-hoc: per clock (true + 40 wrong), its 3 strongest tests over all series,
refolded with y - mean. A test whose p collapses without the mean is a fold alias. (Line masks not applied: raw minima.)"""
import sys, os, json, importlib.util, numpy as np
from multiprocessing import Pool
script, ser, out = sys.argv[1:4]; out = os.path.abspath(out)
os.chdir(os.path.dirname(os.path.abspath(os.path.expanduser(script)))); sys.argv = ["x", ser, "/dev/null", "--nproc", "1"]
spec = importlib.util.spec_from_file_location("m", os.path.basename(script)); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
def job(q):
    s, ver = m.VERS[q]; br = m.pipeline(m.R[:, s], ver); res = []
    for c in m.RATE:
        ks = m.ks_for(c); per = 1 / (ks * m.RATE[c]); M = m.M_for(c)
        for name, sel in (("short", per < 1.0), ("long", per >= 1.0)):
            if not sel.any() or name not in br: continue
            ii, y = br[name]; kk = ks[sel]; y0 = y - y.mean()
            for si, sc in enumerate(m.SC):
                ph = m.BASE[c][ii] * sc; p = m.spec_tests(y, ph, kk, M); fr = kk * sc * m.RATE[c]; p = np.where(m.notch(fr), 1.0, p)
                top = np.argsort(p)[:3]; p0 = m.spec_tests(y0, ph, kk[top], M)
                res += [(si, f"{m.NAMES[s]} {ver}", c, int(kk[t]), float(p[t]), float(p0[j]), float(fr[t])) for j, t in enumerate(top)]
    return res
if __name__ == "__main__":
    with Pool(int(os.environ.get("AP_NPROC", "12"))) as p: R = [r for rr in p.map(job, range(len(m.VERS))) for r in rr]
    json.dump(R, open(out, "w"))
    for si in range(len(m.SC)):
        rr = sorted([r for r in R if r[0] == si], key=lambda r: r[4])[:2]
        flag = " ALIAS" if rr and rr[0][4] < 1e-8 and rr[0][5] > 1e3 * rr[0][4] else ""
        print(f"clock {si:2d} sc {m.SC[si]:.5f}: " + "; ".join(f"{r[1]} {r[2]} k={r[3]} f={r[6]:.4f} p {r[4]:.1e} -> no-mean {r[5]:.1e}" for r in rr) + flag, flush=True)
