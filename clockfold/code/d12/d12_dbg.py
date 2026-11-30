import sys, os, numpy as np, pickle
sys.argv = ["x", "1", "/dev/null"]
src = open(os.path.expanduser("~/d12/d12_run.py")).read(); exec(src.split("res = dict(")[0])
r = pickle.load(open(os.path.expanduser("~/d12/runs/scr01.pkl"), "rb")); t2 = np.array(r["T2"]).reshape(-1, 4)
i = int(np.argmin(t2.min(1))); print("star", i, "dec", SDEC[i], "T2 per L", t2[i])
inc, P = cone_and_mu(SRA[i], SDEC[i]); mu = P.sum(); n = int(inc.sum()); t = np.sort(mjd[inc])
print("n", n, "mu", round(mu, 2), "LT_TOT", round(LT_TOT, 1), "span", t.min(), t.max())
d = np.diff(t); print("smallest gaps (days):", np.sort(d)[:10])
print("events with identical mjd in whole sample:", len(mjd) - len(np.unique(mjd)))
print("fraction of events outside uptime runs:", np.mean((LT(mjd + 1e-9) - LT(mjd - 1e-9)) == 0))
