#!/usr/bin/env python3
# D23 driver. Usage: d23_run.py test | gates | real
#   test   before sealing: gates logic on control series only, output to test/, creates no marker
#   gates  after sealing: G1 and the G4 rehearsal on control series only; writes GATES.txt and, if both pass, GATES_OK
#   real   scores the real series; refuses without SEALED_OK and GATES_OK and unless every checksum verifies
import numpy as np, sys, os, subprocess, datetime
from d23_lib import *
mode = sys.argv[1] if len(sys.argv) > 1 else ""
if mode not in ("test", "gates", "real"): sys.exit("usage: d23_run.py test | gates | real")
os.chdir(OUT)
def verify():
    if not os.path.exists("SEALED_OK"): sys.exit("REFUSED: not sealed (no SEALED_OK)")
    for f in ("D23_PREREG.sha256", "d23_code.sha256", "d23_data.sha256"):
        if subprocess.run(["sha256sum", "-c", "--quiet", f], capture_output=True).returncode != 0: sys.exit("REFUSED: checksum mismatch in " + f)
if mode in ("gates", "real"): verify()
if mode == "real" and not os.path.exists("GATES_OK"): sys.exit("REFUSED: gates not passed (no GATES_OK)")
t, F, A, B = load(); VA, VB = load_virgo(); n = len(t); X = design(t, F); f = freqs(t); C, S_ = basis(t, f); M = masks(f); P = 1 / f
Dg, Dv = (A - B) / 2, (VA - VB) / 2; Dd = Dg - Dv                 # control series: GOLF, VIRGO, GOLF minus VIRGO
NUL = {"GOLF": null_sets(Dg, X, C, S_, 0), "VIRGO": null_sets(Dv, X, C, S_, 20), "DIFF": null_sets(Dd, X, C, S_, 30)}
THR = {s: {k: np.sort(NUL[s][1][:, m].max(1))[-10] for k, m in M.items()} for s in NUL}
out = []
def say(s): out.append(s); print(s, flush=True)

def families(y, s, label):
    mu, Z, _ = NUL[s]; r = resid(y, X); z = pgram(r, C, S_) / mu; top = {}
    say("\nSERIES %s | sd of the residual about the activity model %.4f uHz" % (label, r.std()))
    for k, m in M.items():
        zz = np.where(m, z, -1); j = int(np.argmax(zz)); nm = Z[:, m].max(1); p = (1 + np.sum(nm >= zz[j])) / (1 + len(nm)); top[k] = (j, zz[j], zz[j] > THR[s][k])
        say("   %-12s maximum %.2f at period %.1f d | threshold %.2f | family-wise p %.4f | %s" % (k, zz[j], P[j], THR[s][k], p, "ABOVE THRESHOLD" if zz[j] > THR[s][k] else "below"))
        kept = []
        for i in [i for i in np.argsort(zz)[::-1] if m[i]][:60]:
            if all(abs(i - q) > 4 for q in kept): kept.append(i)
        say("                five highest separate peaks: " + ", ".join("%.2f at %.1f d" % (z[i], P[i]) for i in kept[:5]))
    return z, top

def score(gA, gB, vA, vB, label):
    # primary: GOLF S = (A + B)/2. Returns True if a candidate is reported.
    y = (gA + gB) / 2; yv = (vA + vB) / 2
    z, top = families(y, "GOLF", "GOLF (primary), " + label)
    med = np.median(z[M["candidate"]]); lim = np.percentile(np.median(NUL["GOLF"][1][:, M["candidate"]], axis=1), 99); g3 = med < lim
    say("   G3 background: median of the statistic over the candidate family %.3f | 99th percentile of the null %.3f -> %s" % (med, lim, "PASS" if g3 else "FAIL: candidate family NOT CALIBRATED, cannot yield a candidate"))
    j, zj, above = top["candidate"]; cand = False
    if above:
        say("   candidate-family maximum is above threshold; checks at period %.1f d:" % P[j])
        q = lambda s, pc: np.percentile(NUL[s][1][:, j], pc)
        ra, rb = resid(gA, X), resid(gB, X); za, zb = pgram(ra, C, S_)[j] / NUL["GOLF"][0][j], pgram(rb, C, S_)[j] / NUL["GOLF"][0][j]
        dph = abs(np.degrees(np.angle(cplx(ra, C, S_)[j] * np.conj(cplx(rb, C, S_)[j])))); ca = za > q("GOLF", 95) and zb > q("GOLF", 95) and dph <= 60
        say("   (a) both halves: A %.2f, B %.2f, 95th percentile of the null %.2f, phase difference %.0f deg -> %s" % (za, zb, q("GOLF", 95), dph, "holds" if ca else "FAILS"))
        rf, rs = index_ratio(F, t, C, S_, j), index_ratio(sn_means(t), t, C, S_, j); cb = rf < 9.0 and rs < 9.0
        say("   (b) not in the activity indices: power over local median, F10.7 %.2f, sunspot number %.2f, limit 9.0 -> %s" % (rf, rs, "holds" if cb else "FAILS"))
        rg, rv = resid(y, X), resid(yv, X); zv = pgram(rv, C, S_)[j] / NUL["VIRGO"][0][j]
        dph = abs(np.degrees(np.angle(cplx(rg, C, S_)[j] * np.conj(cplx(rv, C, S_)[j])))); cc = zv > q("VIRGO", 95) and dph <= 60
        say("   (c) second instrument: VIRGO %.2f, 95th percentile of its null %.2f, phase difference from GOLF %.0f deg -> %s" % (zv, q("VIRGO", 95), dph, "holds" if cc else "FAILS"))
        zd = pgram(resid(y - yv, X), C, S_)[j] / NUL["DIFF"][0][j]; cd = zd < q("DIFF", 99)
        say("   (d) not instrumental: GOLF minus VIRGO %.2f, 99th percentile of its null %.2f -> %s" % (zd, q("DIFF", 99), "holds" if cd else "FAILS"))
        cand = g3 and ca and cb and cc and cd
    say("   RESULT (%s): %s" % (label, "CANDIDATE" if cand else "no candidate"))
    families(yv, "VIRGO", "VIRGO green (second instrument; leads only), " + label)
    families(y - yv, "DIFF", "GOLF minus VIRGO (instrumental differences; leads only), " + label)
    return cand

say("D23 %s | %s | 36-day segments %d | frequencies %d" % (mode.upper(), datetime.datetime.now().strftime("%Y-%m-%d %H:%M"), n, len(f)))
for s in NUL: say("thresholds %-5s: %s" % (s, ", ".join("%s %.2f" % kv for kv in THR[s].items())))
if mode in ("test", "gates"):
    g1 = True
    for s in NUL:
        frac = {k: float(np.mean(NUL[s][2][:, m].max(1) > THR[s][k])) for k, m in M.items()}; ok = 0.003 <= frac["candidate"] <= 0.020
        if s == "GOLF": g1 = ok
        say("G1 null calibration %-5s, 1,000 further control realisations above threshold: %s%s" % (s, ", ".join("%s %.3f" % kv for kv in frac.items()), " -> candidate family %s" % ("PASS" if ok else "FAIL") if s == "GOLF" else ""))
    r1 = np.random.default_rng([23, 9]).choice([-1, 1], n); r2 = np.random.default_rng([23, 10]).choice([-1, 1], n)
    # rehearsal: control series in place of the real ones. The same signs are used for GOLF and VIRGO because their
    # noise is largely shared; halves are built so that (A' + B')/2 equals the series.
    y, e, yv, ev = Dg * r1, Dg * r2, Dv * r1, Dv * r2
    g4 = not score(y + e, y - e, yv + ev, yv - ev, "REHEARSAL, control series in place of the real ones")
    say("\nG4 rehearsal reports no candidate -> %s" % ("PASS" if g4 else "FAIL"))
    if mode == "test": os.makedirs("test", exist_ok=True); open("test/TEST_GATES.txt", "w").write("\n".join(out) + "\n")
    else:
        open("GATES.txt", "w").write("\n".join(out) + "\n")
        if g1 and g4: open("GATES_OK", "w").write(datetime.datetime.now().isoformat() + "\n")
else:
    score(A, B, VA, VB, "REAL")
    open("D23_RESULT.txt", "w").write("\n".join(out) + "\n")
