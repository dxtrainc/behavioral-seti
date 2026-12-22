#!/usr/bin/env python3
# D24 driver. Usage: d24_run.py test | gates | real
#   test   before sealing: gates logic on surrogates only, output to test/, creates no marker
#   gates  after sealing: G1 and the G4 rehearsal on surrogates only; writes GATES.txt and, if both pass, GATES_OK
#   real   scores the real series; refuses without SEALED_OK and GATES_OK and unless every checksum verifies
import numpy as np, sys, os, subprocess, datetime
from d24_lib import *
mode = sys.argv[1] if len(sys.argv) > 1 else ""
if mode not in ("test", "gates", "real"): sys.exit("usage: d24_run.py test | gates | real")
os.chdir(OUT)
def verify():
    if not os.path.exists("SEALED_OK"): sys.exit("REFUSED: not sealed (no SEALED_OK)")
    for f in ("D24_PREREG.sha256", "d24_code.sha256", "d24_data.sha256"):
        if subprocess.run(["sha256sum", "-c", "--quiet", f], capture_output=True).returncode != 0: sys.exit("REFUSED: checksum mismatch in " + f)
if mode in ("gates", "real"): verify()
if mode == "real" and not os.path.exists("GATES_OK"): sys.exit("REFUSED: gates not passed (no GATES_OK)")
j0, x = load(); n = len(x); y, ok = detrend(x); f = grid(n); FAM = families(f, n); mc = FAM["candidate"]; H = n // 2
out = []
def say(s): out.append(s); print(s, flush=True)
def nullset(seed, count):
    rng = np.random.default_rng(seed); mx = {k: [] for k in FAM}; fr = []
    for _ in range(count):
        z = zspec(y * surrogate(y, rng), n); fr.append(np.mean(z[mc] > 5))
        for k, m in FAM.items(): mx[k].append(z[m].max())
    return {k: np.array(v) for k, v in mx.items()}, np.array(fr)
def half_stat(yy, fj):
    # largest z within one resolution element of frequency fj, in each half of the record scored alone
    r = []
    for seg in (yy[:H], yy[H:]):
        m = len(seg); fh = grid(m); z = zspec(seg, m); r.append(z[np.abs(fh - fj) <= 1.0 / m].max())
    return r
NMX, NFR = nullset([24, 2], 1000); THR = {k: np.sort(v)[-10] for k, v in NMX.items()}

def score(yy, label):
    z = zspec(yy, n); say("\nSERIES: %s" % label)
    fr = np.mean(z[mc] > 5); lo, hi = np.percentile(NFR, [0.5, 99.5]); g3 = lo <= fr <= hi
    say("G3 background: fraction of candidate frequencies with z > 5 = %.5f | surrogates 0.5th to 99.5th percentile %.5f to %.5f -> %s" % (fr, lo, hi, "PASS" if g3 else "FAIL: candidate family NOT CALIBRATED, cannot yield a candidate"))
    cand = False
    for k, m in FAM.items():
        zz = np.where(m, z, -1); j = int(np.argmax(zz)); p = (1 + np.sum(NMX[k] >= zz[j])) / (1 + len(NMX[k])); above = zz[j] > THR[k]
        say("%-14s maximum %.2f at period %.4f d | threshold %.2f | family-wise p %.4f | %s" % (k, zz[j], 1 / f[j], THR[k], p, "ABOVE THRESHOLD" if above else "below"))
        kept = []
        for i in np.argsort(zz)[::-1][:400]:
            if m[i] and all(abs(i - q) > 8 for q in kept): kept.append(i)
            if len(kept) == 5: break
        say("               five highest separate peaks: " + ", ".join("%.2f at %.4f d" % (z[i], 1 / f[i]) for i in kept))
        if k == "candidate" and above:
            h1, h2 = half_stat(yy, f[j]); rng = np.random.default_rng([24, 5]); hs = np.array([half_stat(y * surrogate(y, rng), f[j]) for _ in range(200)])
            q1, q2 = np.percentile(hs[:, 0], 95), np.percentile(hs[:, 1], 95); ca = h1 > q1 and h2 > q2
            say("   (a) both halves: first %.2f (95th percentile of surrogates %.2f), second %.2f (%.2f) -> %s" % (h1, q1, h2, q2, "holds" if ca else "FAILS"))
            w = ok.astype(float) - ok.mean(); zw = zspec(w, n)[j]; cb = zw < 9.2
            say("   (b) not the gap pattern: statistic of the observed/missing pattern at this frequency %.2f, limit 9.2 -> %s" % (zw, "holds" if cb else "FAILS"))
            cand = g3 and ca and cb
    say("RESULT (%s): %s" % (label, "CANDIDATE" if cand else "no candidate"))
    return cand

say("D24 %s | %s | days %d, with a value %d | frequencies per family %s" % (mode.upper(), datetime.datetime.now().strftime("%Y-%m-%d %H:%M"), n, ok.sum(), {k: int(v.sum()) for k, v in FAM.items()}))
say("thresholds: " + ", ".join("%s %.2f" % kv for kv in THR.items()))
if mode in ("test", "gates"):
    G, _ = nullset([24, 3], 1000); frac = {k: float(np.mean(G[k] > THR[k])) for k in FAM}; g1 = 0.003 <= frac["candidate"] <= 0.020
    say("G1 null calibration, 1,000 further surrogates above threshold: " + ", ".join("%s %.3f" % kv for kv in frac.items()) + " -> candidate family %s" % ("PASS" if g1 else "FAIL"))
    g4 = not score(y * surrogate(y, np.random.default_rng([24, 9])), "REHEARSAL, a surrogate in place of the real series")
    say("G4 rehearsal reports no candidate -> %s" % ("PASS" if g4 else "FAIL"))
    if mode == "test": os.makedirs("test", exist_ok=True); open("test/TEST_GATES.txt", "w").write("\n".join(out) + "\n")
    else:
        open("GATES.txt", "w").write("\n".join(out) + "\n")
        if g1 and g4: open("GATES_OK", "w").write(datetime.datetime.now().isoformat() + "\n")
else:
    score(y, "REAL")
    open("D24_RESULT.txt", "w").write("\n".join(out) + "\n")
