#!/usr/bin/env python3
"""EOVSA one-week pilot (2026-09-27): download raw 1-s visibility scans (IDB, Miriad) from the public Berkeley mirror,
reduce each scan on arrival, delete the raw files.
Reduction per scan (aipy): cross-correlation baselines only; polarizations XX (-5), YY (-6) and, from the scale-up on, the cross-hands XY (-7), YX (-8) (set POLS); visibilities averaged over
four bands (2.5-3.5, 5-6, 9-10, 15-16 GHz; flagged channels excluded), then coherently to 10 s. Saved per scan:
  t10 (JD, 10-s bin centres), bl (i, j), V (n10, nbl, 2 pols, 4 bands) complex64, n (samples per bin), fc (band centre
  frequencies, GHz), source, scanid, antpos.
No clock is used here: reduction and the noise/continuity characterisation that follows are clock-free; the fold is
pre-registered separately, after the noise is measured and before any folding.
Usage: eovsa_pilot.py OUTDIR FIRST_DAY LAST_DAY [PARALLEL]"""
import os, sys, re, time, shutil, datetime as dt, urllib.request
import numpy as np
from concurrent.futures import ProcessPoolExecutor
BASE = "https://research.ssl.berkeley.edu/data/eovsa/IDB"
BANDS = [(2.5, 3.5), (5.0, 6.0), (9.0, 10.0), (15.0, 16.0)]
POLS = tuple(int(x) for x in os.environ.get("EOVSA_POLS", "-5,-6").split(","))
AUTO = os.environ.get("EOVSA_AUTO") == "1"      # also keep per-antenna total power in all 451 channels, 60-s means (spectral fold)
def listing(url):
    for k in range(4):
        try:
            with urllib.request.urlopen(url, timeout=60) as f: return re.findall(r'href="([^"?#/][^"?#]*)"', f.read().decode("latin-1"))
        except Exception: time.sleep(10 * (k + 1))
    return []
def fetch_scan(day, scan, raw):
    d = os.path.join(raw, scan); os.makedirs(d, exist_ok=True)
    for f in ("header", "vartable", "flags", "visdata"):
        dst = os.path.join(d, f)
        if os.path.exists(dst): continue
        for k in range(3):
            try:
                with urllib.request.urlopen(f"{BASE}/{day[:4]}/{day}/{scan}/{f}", timeout=900) as r, open(dst + ".part", "wb") as o:
                    want = r.headers.get("Content-Length"); shutil.copyfileobj(r, o, 1 << 22)
                # 2026-09-28: a dropped connection ended the copy cleanly at 44 of 710 MB and the short file was accepted
                if want is not None and os.path.getsize(dst + ".part") != int(want): raise IOError("short read")
                os.replace(dst + ".part", dst); break
            except Exception:
                time.sleep(20 * (k + 1))
        else:
            return None
    return d
def reduce_scan(path, out):
    import aipy
    uv = aipy.miriad.UV(path); sf = np.array(uv["sfreq"]); src = uv["source"]; sid = uv["scanid"]
    chm = [(sf >= lo) & (sf < hi) for lo, hi in BANDS]; fc = np.array([sf[m].mean() for m in chm])
    rec = {}; auto = {}
    for (crd, t, (i, j)), d, f in uv.all(raw=True):
        p = uv["pol"]
        if i == j:
            if AUTO and p in (-5, -6): auto.setdefault((i, p), []).append((t, np.where(f, np.nan, np.abs(d)).astype(np.float32)))
            continue
        if p not in POLS: continue
        v = np.where(f, np.nan + 0j, d); rec.setdefault((i, j), {}).setdefault(p, []).append((t, [np.nanmean(v[m]) for m in chm]))
    if not rec: return None
    bls = sorted(rec); tall = np.array(sorted({t for b in rec.values() for pl in b.values() for t, _ in pl}))
    # guard (2026-09-27): a stray timestamp made one scan's 10-s grid span years and a worker reached 432 GB (OOM-killed)
    tm = np.median(tall); good_t = np.abs(tall - tm) < 1.0; tall = tall[good_t]
    t0 = tall[0]; b10 = np.floor((tall - t0) * 8640).astype(int); n10 = b10.max() + 1
    if n10 > 720: return None                                    # > 2 h of 10-s bins: not a normal scan; skip
    keep_t = set(tall.tolist())
    rec = {bl: {p: [r for r in pl if r[0] in keep_t] for p, pl in pp.items()} for bl, pp in rec.items()}
    V = np.zeros((n10, len(bls), len(POLS), len(BANDS)), np.complex64); N = np.zeros((n10, len(bls), len(POLS), len(BANDS)), np.int16)
    tix = {t: k for k, t in zip(b10, tall)}
    for bi, bl in enumerate(bls):
        for pi, p in enumerate(POLS):
            for t, vals in rec[bl].get(p, []):
                k = tix[t]; vv = np.array(vals); ok = np.isfinite(vv)
                V[k, bi, pi, ok] += vv[ok]; N[k, bi, pi, ok] += 1
    V = np.where(N > 0, V / np.maximum(N, 1), np.nan)
    if AUTO and auto:
        ants = sorted({a for a, _ in auto}); at = np.array(sorted({t for v in auto.values() for t, _ in v if abs(t - tm) < 1.0}))
        b60 = np.floor((at - at[0]) * 1440).astype(int); n60 = b60.max() + 1; bix = dict(zip(at, b60))
        A = np.zeros((n60, len(ants), 2, len(sf)), np.float64); C = np.zeros((n60, len(ants), 2, len(sf)), np.int16)
        for (a, p), rows in auto.items():
            ai = ants.index(a); pi = 0 if p == -5 else 1
            for t, spec_ in rows:
                if t not in bix: continue
                k = bix[t]; okc = np.isfinite(spec_); A[k, ai, pi, okc] += spec_[okc]; C[k, ai, pi, okc] += 1
        A = np.where(C > 0, A / np.maximum(C, 1), np.nan).astype(np.float32)
        aout = out.replace(os.sep + "red" + os.sep, os.sep + "auto" + os.sep)
        np.savez_compressed(aout, t60=at[0] + (np.arange(n60) + 0.5) / 1440, ants=np.array(ants), P=A, sfreq=sf, source=str(src))
    np.savez_compressed(out, t10=t0 + (np.arange(n10) + 0.5) / 8640, bl=np.array(bls), V=V.astype(np.complex64), n=N, fc=fc,
                        source=str(src), scanid=str(sid), antpos=np.array(uv["antpos"]), pols=np.array(POLS))
    return n10
def reduce_isolated(path, out):
    """reduce_scan in a forked child (2026-09-28): Miriad calls exit() on a truncated file ("End of file detected"), which
    killed a pool worker and broke the whole ProcessPool. The child's death is now caught here."""
    r, w = os.pipe(); pid = os.fork()
    if pid == 0:
        os.close(r)
        try:
            n = reduce_scan(path, out); msg = f"ok {n or 0}"
        except Exception as e:
            msg = "exc " + repr(e)[:60]
        os.write(w, msg.encode()); os._exit(0)
    os.close(w); data = b""
    while True:
        c = os.read(r, 4096)
        if not c: break
        data += c
    os.close(r); _, st = os.waitpid(pid, 0)
    if not data: return "died", st
    kind, _, val = data.decode().partition(" ")
    return kind, val
def one(args):
    ds, s, raw, red = args
    for attempt in range(2):                       # a reader death may be a truncated download: fetch once more
        p = fetch_scan(ds, s, raw)
        if p is None: return s, "fetch failed"
        kind, val = reduce_isolated(p, os.path.join(red, s + ".npz"))
        shutil.rmtree(p, ignore_errors=True)
        if kind != "died": break
    if kind == "ok": res = f"{val} x 10 s" if int(val) else "no cross data"
    elif kind == "exc": res = "reduce failed " + val
    else: res = f"reader died (status {val}), skipped after refetch"
    return s, res
def main():
    OUT, d0, d1 = sys.argv[1], dt.date.fromisoformat(sys.argv[2]), dt.date.fromisoformat(sys.argv[3])
    par = int(sys.argv[4]) if len(sys.argv) > 4 else 3
    import resource; resource.setrlimit(resource.RLIMIT_AS, (16 << 30, 16 << 30))   # 16 GB per process: no repeat of the OOM
    red = os.path.join(OUT, "red"); raw = os.path.join(OUT, "raw"); os.makedirs(red, exist_ok=True); os.makedirs(raw, exist_ok=True)
    os.makedirs(os.path.join(OUT, "auto"), exist_ok=True)
    day = d0; t0 = time.time(); ns = 0
    while day <= d1:
        ds = f"{day:%Y%m%d}"; scans = [s.rstrip("/") for s in listing(f"{BASE}/{day:%Y}/{ds}/") if s.startswith("IDB")]
        todo = [s for s in scans if not os.path.exists(os.path.join(red, s + ".npz")) or (AUTO and not os.path.exists(os.path.join(OUT, "auto", s + ".npz")))]
        with ProcessPoolExecutor(par) as ex:
            for s, res in ex.map(one, [(ds, s_, raw, red) for s_ in todo]):
                ns += 1; print(f"  {s}: {res}", flush=True)
        el = time.time() - t0
        print(f"{ds}: {len(scans)} scans ({len(todo)} new); {el/3600:.2f} h elapsed; {ns} scans total", flush=True)
        day += dt.timedelta(days=1)
    print("DONE", flush=True)
if __name__ == "__main__":
    main()
