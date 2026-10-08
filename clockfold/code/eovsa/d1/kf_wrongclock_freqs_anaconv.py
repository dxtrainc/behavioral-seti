#!/usr/bin/env python3
"""[kf_analyze NOTCH CONVENTION variant] POST-HOC (not registered; cannot change the registered D1-D Test 11 null). Where do the wrong clocks fire?
For each of the 40 wrong clocks, every COUNTED test (exactly kf_analyze.py's leave-one-out mask: day notch + lines found by
the other wrong clocks of that key) of a real key with p < the Bonferroni threshold. Their absolute frequencies are
clustered (gap < 2 resolution elements); a cluster hit by many clocks at different harmonics = a fixed line in the data.
Also: the true clock's leading frequency (carrS k=449) against those clusters.
Usage: kf_wrongclock_freqs.py FOLD.npz KEYS.npz"""
import sys, numpy as np
from collections import defaultdict
F = np.load(sys.argv[1]); K = np.load(sys.argv[2])
NREAL, SC, span = int(F["nreal"]), F["SC"], float(F["span"]); names = list(K["names"][:NREAL]); fams = list(K["fams"][:NREAL])
CL = ["carr", "eq", "core", "carrS", "eqS", "coreS"]; NOTCH, SIDDAY = 2.5 / 27, 0.99727; TOL = 2.0 / span; THR = 1.58e-9
def daynotch(f): a = np.abs(f - np.round(f)); b = np.abs(f - np.round(f * SIDDAY) / SIDDAY); return (np.minimum(a, b) < NOTCH) & (f > 0.5)
fires = []                                   # (si, clock, pol, key, k, f, p)
for p in range(2):
    for c in CL:
        ks = F[f"ks_{c}"]; rate = float(F[f"rate_{c}"])
        if f"rot|{p}|{c}|0" not in F.files: continue
        PW = {si: F[f"rot|{p}|{c}|{si}"][:NREAL] for si in range(1, len(SC))}
        FW = {si: ks * SC[si] * rate for si in range(1, len(SC))}
        for si in range(1, len(SC)):
            for key, j in np.argwhere(PW[si] < THR):
                f = FW[si][j]
                if daynotch(np.array([ks[j] * rate]))[0]: continue   # kf_analyze convention: notch placed at the TRUE-clock frequency
                L = np.concatenate([FW[s][PW[s][key] < 1e-4] for s in PW if s != si])
                if len(L) and np.min(np.abs(L - f)) < TOL: continue
                fires.append((si, c, "XY"[p], int(key), int(ks[j]), float(f), float(PW[si][key, j])))
bits = F["pm_bits"]; pmf = []                 # p-mode block: kf_analyze's tolerance 2/25000, no notch; bits k = cycles of the GOLF phase per bit
for p in range(2):
    if f"pm|{p}|pmode|0" not in F.files: continue
    nb = F[f"pm|{p}|pmode|0"].shape[1]; PW = {si: F[f"pm|{p}|pmode|{si}"][:NREAL, :nb] for si in range(1, len(SC))}
    for si in range(1, len(SC)):
        for key, j in np.argwhere(PW[si] < THR):
            fk = SC[si] / bits[j]; L = np.concatenate([(SC[s] / bits[:nb])[PW[s][key] < 1e-4] for s in PW if s != si])
            if len(L) and np.min(np.abs(L - fk)) < 2.0 / 25000: continue
            pmf.append((si, "XY"[p], int(key), int(bits[j]), float(SC[si]), float(PW[si][key, j])))
    t0 = F[f"pm|{p}|pmode|0"][:NREAL, :nb]; print(f"p-mode pol{'XY'[p]}: TRUE clock best p {t0.min():.1e} (bit k={int(bits[np.unravel_index(t0.argmin(), t0.shape)[1]])})")
print(f"p-mode wrong-clock counted tests below {THR:.2e}: {len(pmf)}; clocks firing {len(set(x[0] for x in pmf))}/40")
by = defaultdict(list)
for x in pmf: by[(x[0], x[4])].append(x)
for (si, sc), mem in sorted(by.items(), key=lambda kv: min(y[5] for y in kv[1]))[:25]:
    print(f"  wrong p-mode clock {si:2d} scale {sc:.4f} ({100*(sc-1):+.2f}%): {len(mem):5d} tests, {len(set(y[2] for y in mem)):4d} keys, bits {sorted(set(y[3] for y in mem))}, pols {''.join(sorted(set(y[1] for y in mem)))}, min p {min(y[5] for y in mem):.1e}")
sc_f = np.array(sorted(set(x[4] for x in pmf))); print(f"  firing scales: {np.round((sc_f-1)*100, 2).tolist()} %;  all 40 scales: {np.round((np.sort(SC[1:])-1)*100, 2).tolist()} %")
print(f"POST-HOC: counted wrong-clock tests below {THR:.2e}: {len(fires)} (clocks firing: {len(set(x[0] for x in fires))}/40); resolution {TOL/2:.4f} c/d")
fs = np.array(sorted(x[5] for x in fires)); groups, cur = [], [fs[0]]
for v in fs[1:]:
    if v - cur[-1] < TOL: cur.append(v)
    else: groups.append(cur); cur = [v]
groups.append(cur)
rows = []
for g in groups:
    lo, hi = min(g), max(g); mem = [x for x in fires if lo - 1e-9 <= x[5] <= hi + 1e-9]
    rows.append((len(set(x[0] for x in mem)), np.mean(g), lo, hi, mem))
rows.sort(key=lambda r: (-r[0], r[1]))
print("clusters of firing frequencies (most wrong clocks first):")
print("  clocks  f (c/d)   period      span (c/d)        tests  keys  families  pols  clock families    min p")
for n, fm, lo, hi, mem in rows[:20]:
    print(f"  {n:6d}  {fm:8.4f}  {1440/fm:6.1f} min  {lo:.4f}-{hi:.4f}  {len(mem):6d}  {len(set(x[3] for x in mem)):4d}  {len(set(fams[x[3]] for x in mem)):8d}  {''.join(sorted(set(x[2] for x in mem))):4s}  "
          f"{','.join(sorted(set(x[1] for x in mem))):17s} {min(x[6] for x in mem):.1e}")
print(f"  ... {len(rows)} clusters in all")
ft = 449 * float(F["rate_carrS"]); print(f"true leading test carrS k=449: f {ft:.4f} c/d ({1440/ft:.1f} min)")
d = sorted(rows, key=lambda r: abs(r[1] - ft))[:3]
for n, fm, lo, hi, mem in d: print(f"  nearest cluster {fm:.4f} c/d: {abs(fm-ft)/(TOL/2):.1f} resolution elements away, {n} clocks, pols {''.join(sorted(set(x[2] for x in mem)))}, min p {min(x[6] for x in mem):.1e}")
# do the clusters sit on a comb? check spacing against simple bases
cf = np.array(sorted(r[1] for r in rows if r[0] >= 3))
print(f"clusters hit by >= 3 clocks: {len(cf)}; frequencies {np.round(cf, 3).tolist()}")
for base, lab in ((1.0, "1 c/d"), (1 / SIDDAY, "sidereal day"), (0.5, "1/2 c/d")):
    r = (cf / base) % 1; r = np.minimum(r, 1 - r); print(f"  distance to multiples of {lab:12s}: median {np.median(r):.3f} cycles (0.25 = random)")
