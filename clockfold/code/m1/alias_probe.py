"""alias_probe.py SCRIPT SER OUT.json [--const] -- post-hoc audit (not registered): sampling-comb aliases in the binned fold.
Folds an all-ones series on each series' own kept samples (the window), true clock + the registered 40 wrong clocks, and
the real series on the true clock. A counted harmonic is EXPOSED when the window's own test there has p < 1e-6."""
import sys, os, json, time, importlib.util, numpy as np
from multiprocessing import Pool
script, ser, out = sys.argv[1:4]; const = "--const" in sys.argv; out = os.path.abspath(out)
os.chdir(os.path.dirname(os.path.abspath(os.path.expanduser(script))))
ARGV0 = list(sys.argv); sys.argv = ["x", ser, "/dev/null", "--nproc", "1"] + (["--const"] if const else [])
spec = importlib.util.spec_from_file_location("m", os.path.basename(script)); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
WP = 1e-6
WRONG = "--wrong" in ARGV0
EXTRA = [float(x) for x in os.environ.get("AP_SC", "").split(",") if x]
SCS = [1.0] + (list(m.SC[1:]) if WRONG else []) + EXTRA          # index 0 = true clock
def probe(q):
    s, ver = m.VERS[q]; br = m.pipeline(m.R[:, s], ver); res = []
    for c in m.RATE:
        ks = m.ks_for(c); per = 1 / (ks * m.RATE[c]); M = m.M_for(c)
        for name, sel in (("short", per < 1.0), ("long", per >= 1.0)):
            if not sel.any() or name not in br: continue
            ii, y = br[name]; one = np.ones_like(y); kk = ks[sel]
            for si, sc in enumerate(SCS):
                ph = m.BASE[c][ii] * sc; pw = m.spec_tests(one, ph, kk, M)
                fr = kk * sc * m.RATE[c]; cnt = ~m.notch(fr)
                ex = np.where((pw < WP) & cnt)[0]
                row = dict(sc=float(sc), q=q, series=f"{m.NAMES[s]} {ver}", clock=c, branch=name, si=si, M=M, n=len(y),
                           exposed=[(int(kk[i]), float(pw[i]), float(fr[i])) for i in ex])
                if si == 0:
                    pd_ = m.spec_tests(y, ph, kk, M); j = int(np.argmin(np.where(cnt, pd_, 1.0)))
                    row["data_min"] = (int(kk[j]), float(pd_[j]), bool(j in set(ex.tolist())))
                    row["data_at_exposed"] = [(int(kk[i]), float(pd_[i])) for i in ex]
                res.append(row)
            if q > 0: pass
    return res
if __name__ == "__main__":
    t0 = time.time(); NP = int(os.environ.get("AP_NPROC", "8"))
    with Pool(min(NP, len(m.VERS))) as p: R_ = [r for rr in p.map(probe, range(len(m.VERS))) for r in rr]
    json.dump(dict(script=script, ser=ser, cadence_s=float(np.median(np.diff(m.T)) * 86400), rows=R_, secs=time.time() - t0), open(out, "w"))
    T_ = [r for r in R_ if r["si"] == 0]; W_ = [r for r in R_ if r["si"] > 0]
    ne = sum(len(r["exposed"]) for r in T_); dm = min(T_, key=lambda r: r["data_min"][1])
    exd = [(r["series"], r["clock"], k, p) for r in T_ for k, p in r["data_at_exposed"]]
    NW = 40 if WRONG else 0
    wc = sorted({r["si"] for r in W_ if r["exposed"] and r["si"] <= NW})
    for r in W_:
        if r["si"] > NW and r["exposed"]: print("   extra sc", r["sc"], r["series"], r["clock"], r["exposed"][:3])
    print(f"{os.path.basename(ser)}: cadence {np.median(np.diff(m.T))*86400:.1f} s; TRUE clock exposed counted tests {ne}; "
          f"min data p at exposed {min([e[3] for e in exd], default=float('nan')):.2e}; overall true-clock min p {dm['data_min'][1]:.2e} "
          f"({dm['series']} {dm['clock']} k={dm['data_min'][0]}; exposed={dm['data_min'][2]}); wrong clocks with an exposed test {(str(len(wc)) + '/40') if WRONG else 'not run'}; "
          f"{time.time()-t0:.0f} s", flush=True)
    for e in sorted(exd, key=lambda e: e[3])[:5]: print("   true exposed:", e)
