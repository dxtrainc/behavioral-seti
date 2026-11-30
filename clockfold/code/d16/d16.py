#!/usr/bin/env python3
"""d16.py -- D16 (D16_PREREG.txt): what the 30-observable combination sweep can detect.

  d16.py gate      -> runs/gate.txt   (no injection, b extra-shifted; 0 recovered required)
  d16.py inject    -> runs/inj.txt    (S0 control + S1/S2/S3 aligned-ratio signals on 12 sweep pairs)

The channels and the sweep's functions come from executing sweep30.py's own source up to `names=list(CH.keys())`.
"""
import datetime as dt, os, re, sys, time, itertools
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); os.makedirs("runs", exist_ok=True)
SRC = os.path.expanduser("~/sweep30.py")
THR = 0.05 / 1074                      # the sweep's Bonferroni
NMAX = 60000                           # recovered iff <= 1 exceedance in 60,000 shifts
EPS = [0.003, 0.01, 0.03, 0.1, 0.3]
NPROC = int(os.environ.get("D16_NPROC", "14"))

# ---- the sweep, verbatim: channels + functions ----
_src = open(SRC).read()
_cut = _src.index("names=list(CH.keys())")
NS = {"__name__": "sweep30_prefix"}
_cwd = os.getcwd(); os.chdir(os.path.expanduser("~"))
exec(compile(_src[:_cut], SRC, "exec"), NS)          # builds CH exactly as the sweep did (prints its own progress)
_f0 = _src.index("# ---------- dimensionless combinations"); _f1 = _src.index("NSH=", _f0)
exec(compile(_src[_f0:_f1], SRC, "exec"), NS)        # prep and forms_pre, defined after the channel block in the sweep
os.chdir(_cwd)
CH, prep, forms_pre, stat, _seed = NS["CH"], NS["prep"], NS["forms_pre"], NS["stat"], NS["_seed"]
_cat = re.search(r"CAT=\{.*?\}", _src[_src.index("CAT={"):], re.S).group(0)
CAT = eval(_cat[4:])
names = list(CH.keys())


def say(f, s):
    print(s, flush=True); f.write(s + "\n"); f.flush()


def draw_pairs():
    testable = {}
    for i, j in itertools.combinations(range(len(names)), 2):
        a, b = names[i], names[j]
        if (np.isfinite(CH[a]) & np.isfinite(CH[b])).sum() < 2000: continue
        k = " x ".join(sorted([CAT[a], CAT[b]])); testable.setdefault(k, []).append((a, b))
    rng = np.random.default_rng(20261020); out = []
    for k in sorted(testable):
        idx = rng.choice(len(testable[k]), 4, replace=False)
        out += [(k, testable[k][t]) for t in sorted(idx)]
    return out, {k: len(v) for k, v in testable.items()}


def modulation(shape, n, eps, seed):
    rng = np.random.default_rng(seed)
    if shape == "S3":
        t = np.arange(n); return 1 + eps * np.sin(2 * np.pi * t / 27.2753 + rng.uniform(0, 2 * np.pi))
    tau = {"S0": 10.0, "S1_3d": 3.0, "S1_10d": 10.0, "S1_30d": 30.0, "S2": 10.0}[shape]
    q = np.empty(n); i = 0; s = 1.0
    while i < n:
        L = max(1, int(rng.exponential(tau)))
        if shape == "S2": s = rng.choice([-1.0, -1 / 3, 1 / 3, 1.0])
        q[i:i + L] = s; i += L
        if shape != "S2": s = -s
    return 1 + eps * q


def trial(a_nm, b_nm, shape, eps, seed, extra_shift=False):
    """True if some form has <= 1 exceedance in 60,000 shifts (p < 4.66e-5); the null loop stops at 2 exceedances."""
    a, b = CH[a_nm].copy(), CH[b_nm].copy()
    key = (a_nm, b_nm, shape, eps, seed)
    if shape != "none":
        m = modulation(shape, len(a), eps, _seed("D16mod", *key))
        a = a * m
        if shape != "S0": b = b / m
    ov = np.isfinite(a) & np.isfinite(b); x, y = a[ov], b[ov]
    if extra_shift:
        r0 = np.random.default_rng(_seed("D16gate", *key)); y = np.roll(y, int(r0.integers(365, len(y) - 365)))
    ra, da = prep(x); rb, db = prep(y); n = len(rb)
    for fname, fv in forms_pre(ra, da, rb, db).items():
        obs = stat(fv)
        if not np.isfinite(obs): continue
        r = np.random.default_rng(_seed("D16null", *key, fname)); e = 0; k = 0; tries = 0
        while k < NMAX and tries < 3 * NMAX:                      # cap: a form invalid under most shifts cannot spin
            tries += 1
            sh = int(r.integers(30, n - 30)); fb = forms_pre(ra, da, np.roll(rb, sh), np.roll(db, sh))
            if fname not in fb: continue
            v = stat(fb[fname]); k += 1
            if np.isfinite(v) and v >= obs:
                e += 1
                if e >= 2: break
        if e <= 1 and k >= NMAX: return True
    return False


def noise_unit(a_nm, b_nm):
    a, b = CH[a_nm], CH[b_nm]; ov = np.isfinite(a) & np.isfinite(b)
    ra, _ = prep(a[ov]); rb, _ = prep(b[ov]); d = np.diff(np.log(np.maximum(ra, 1e-12)) - np.log(np.maximum(rb, 1e-12)))
    return 1.4826 * np.median(np.abs(d - np.median(d)))


def gate_job(arg):
    (cat, (a, b)), s = arg
    return cat, a, b, s, trial(a, b, "none", 0.0, s, extra_shift=True)


def cond_job(arg):
    (cat, (a, b)), shape = arg; res = []
    for eps in ([0.3] if shape == "S0" else EPS):
        rec = [trial(a, b, shape, eps, s) for s in range(1, 6)]; res.append((eps, sum(rec)))
        if all(rec): break
    return cat, a, b, shape, res


def do_gate():
    log = open("runs/gate.txt", "w"); P, counts = draw_pairs(); t0 = time.time()
    say(log, "D16 gate %s; testable pairs per category %s" % (dt.datetime.now().strftime("%F %T"), counts))
    for cat, (a, b) in P: say(log, "  pair  %-18s %-16s / %-16s  log-ratio increment noise %.4f" % (cat, a, b, noise_unit(a, b)))
    with Pool(NPROC) as pool: R = pool.map(gate_job, [(p, s) for p in P for s in range(1, 6)])
    n = sum(r[4] for r in R)
    say(log, "GATE: %d of %d no-injection trials recovered (0 required) -> %s" % (n, len(R), "PASSED" if n == 0 else "FAILED"))
    say(log, "DONE in %.0f s" % (time.time() - t0))


def do_inject():
    log = open("runs/inj.txt", "w"); P, _ = draw_pairs(); t0 = time.time()
    say(log, "D16 injections %s; recovered = some form p < %.2e (<= 1 exceedance in 60,000); detected = 5/5 seeds" % (dt.datetime.now().strftime("%F %T"), THR))
    jobs = [(p, sh) for p in P for sh in ("S0", "S1_3d", "S1_10d", "S1_30d", "S2", "S3")]
    with Pool(NPROC) as pool:
        for cat, a, b, shape, res in pool.imap_unordered(cond_job, jobs):
            say(log, "  %-18s %-16s / %-16s %-7s %s" % (cat, a, b, shape, "  ".join("eps %.3g: %d/5" % r for r in res)))
    say(log, "DONE in %.0f s" % (time.time() - t0))


if __name__ == "__main__":
    a = sys.argv[1:]
    if not a: sys.exit(__doc__)
    {"gate": do_gate, "inject": do_inject}.get(a[0], lambda: sys.exit(__doc__))()
