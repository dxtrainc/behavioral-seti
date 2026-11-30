import sys, time, numpy as np
sys.argv = ["fold_d8.py", "d8_series.npz", "runs/test", "0", "1", "1", "--dry"]
exec(open("fold_d8.py").read().split("if __name__")[0])
t0 = time.time(); FL.golf_init(); print("golf init", round(time.time() - t0, 1), "s", flush=True)
for it in [("F1v", 100), ("F2v", "Fe II"), ("F3alpha", 0)]:
    t0 = time.time(); _, r = job(it)
    if r is None: print(it, "None"); continue
    nt = sum(len(x[2]) for x in r["true"]); mn = min(float(x[2].min()) for x in r["true"] if len(x[2]))
    pmk = sorted(r["pm"][0].items())[:3] if r["pm"] else None
    print(it, "n", r["n"], "counted rot tests", nt, "min p %.1e" % mn, "masked", len(r["masked"]), "wmin lowest %.1e" % r["wmin"].min(),
          "pm first", pmk, round(time.time() - t0, 1), "s", flush=True)
