"""Join dop_pilot.py daily files into one yearly file in the layout combine_years.py reads.  Usage: mk_dop_year.py DOPDIR OUT.npz"""
import sys, glob, datetime as dt, numpy as np
D, OUT = sys.argv[1], sys.argv[2]; T0 = dt.datetime(2014, 1, 1)
def ttai(s):
    s = s.replace("_TAI", ""); d, tm = s.split("_")
    return dt.datetime.strptime(d, "%Y.%m.%d") + dt.timedelta(seconds=sum(float(x) * m for x, m in zip(tm.split(":"), (3600, 60, 1))))
P = {k: [] for k in ("t", "tobs", "crln", "crlt", "disc", "cell", "mu")}; nd = 0
for f in sorted(glob.glob(f"{D}/red/2014*.npz")):
    z = np.load(f)
    if "empty" in z.files or "t_rec" not in z.files: continue
    nd += 1
    P["t"].append([(ttai(s) - T0).total_seconds() / 86400 for s in z["t_rec"]]); P["tobs"].append([(ttai(s) - T0).total_seconds() / 86400 for s in z["t_obs"]])
    for a, b in (("crln", "crln"), ("crlt", "crlt"), ("disc", "disc"), ("cell", "cellV"), ("mu", "mu")): P[a].append(z[b])
C = {k: np.concatenate([np.asarray(x) for x in v]) for k, v in P.items()}
np.savez(OUT, t0="2014-01-01 00:00:00", clat=np.arange(-55, 56, 10), clon=np.arange(5, 360, 10), **C)
print(f"{OUT}: {len(C['t'])} frames on {nd} days")
