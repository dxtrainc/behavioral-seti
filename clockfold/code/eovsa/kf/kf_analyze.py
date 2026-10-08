#!/usr/bin/env python3
"""Decision rules for Test 11 (KEY_FAMILY_PREREG.txt + Amendments 1-2, MASKED_CANDIDATE_PREREG.txt) on kf_fold_gpu output.
Counted tests: true-clock tests of the REAL keys, both polarizations, not within the solar/sidereal-day notch (+-2.5/27 c/d;
ground-based) and not within two resolution elements of a line that that key's own wrong clocks find (p < 1e-4).
Threshold: Bonferroni at 0.01 over all counted tests; random keys (identical pipeline): if more than 2.5% of them have a
counted test below it, the threshold becomes the 1st percentile of the random keys' minimum p. Leave-one-out over the 40
wrong clocks (real keys): if > 1 fires, the threshold also drops below the second-lowest wrong-clock minimum.
Usage: kf_analyze.py FOLD.npz KEYS.npz [TOPN]"""
import sys, numpy as np
F = np.load(sys.argv[1]); K = np.load(sys.argv[2]); TOP = int(sys.argv[3]) if len(sys.argv) > 3 else 10
NREAL, NK, SC, span = int(F["nreal"]), int(F["nkeys"]), F["SC"], float(F["span"])
names = list(K["names"][:NREAL]) if NREAL <= len(K["names"]) else list(K["names"])
CL = ["carr", "eq", "core", "carrS", "eqS", "coreS"]; NOTCH, SIDDAY = 2.5 / 27, 0.99727; TOL = 2.0 / span
bits = F["pm_bits"]
def daynotch(f): a = np.abs(f - np.round(f)); b = np.abs(f - np.round(f * SIDDAY) / SIDDAY); return (np.minimum(a, b) < NOTCH) & (f > 0.5)
def get(kind, p, c, si): k = f"{kind}|{p}|{c}|{si}"; return F[k] if k in F.files else None
# per (part, pol): arrays of p (keys x tests) and frequencies (tests) for true and wrong scales
blocks = []                                                     # (label, p_true[keys, n], f_true[n], [p_wrong], [f_wrong], notch[n], tol)
for p in range(2):
    for c in CL:
        ks = F[f"ks_{c}"]; rate = float(F[f"rate_{c}"])
        pt = get("rot", p, c, 0)
        if pt is None: continue
        pw = [get("rot", p, c, si) for si in range(1, len(SC))]
        blocks.append((f"{c} pol{'XY'[p]}", pt, ks * rate, pw, [ks * SC[si] * rate for si in range(1, len(SC))], daynotch(ks * rate), TOL, ks))
    pt = get("pm", p, "pmode", 0)
    if pt is not None:
        nb = pt.shape[1]; fk = 1.0 / bits[:nb]; pw = [get("pm", p, "pmode", si) for si in range(1, len(SC))]
        blocks.append((f"pmode pol{'XY'[p]}", pt, fk, [w[:, :nb] for w in pw], [fk * SC[si] for si in range(1, len(SC))], np.zeros(nb, bool), 2.0 / 25000, bits[:nb]))
def lines_for(block, key, excl=None):
    lab, pt, ft, pw, fw, notch, tol, ks = block; L = []
    for si, (a, f) in enumerate(zip(pw, fw), 1):
        if si == excl or a is None: continue
        L.append(f[a[key] < 1e-4])
    return np.concatenate(L) if L else np.array([])
def counted_mask(block, key, excl=None, si=0):
    lab, pt, ft, pw, fw, notch, tol, ks = block
    f = ft if si == 0 else fw[si - 1]
    L = lines_for(block, key, excl); near = (np.min(np.abs(L[:, None] - f[None, :]), 0) < tol) if len(L) else np.zeros(len(f), bool)
    return ~notch & ~near, near
# counted tests, real and random keys
allp, meta, rmin = [], [], np.ones(NK - NREAL)
masked_pool = []
for b in blocks:
    lab, pt, ft, pw, fw, notch, tol, ks = b
    for key in range(NK):
        cm, near = counted_mask(b, key)
        if key < NREAL:
            allp.append(pt[key][cm]); meta += [(key, lab, int(k)) for k in ks[cm]]
            masked_pool += [(key, lab, int(ks[i]), float(pt[key][i]), i) for i in np.flatnonzero(near & ~notch)]
        elif cm.any():
            rmin[key - NREAL] = min(rmin[key - NREAL], pt[key][cm].min())
P = np.concatenate(allp); thr_b = 0.01 / len(P); thr = thr_b
fa = np.mean(rmin < thr_b)
print(f"Test 11: {NREAL} real keys ({len(set(K['fams'][:NREAL]))} families) + {NK - NREAL} random keys; counted tests {len(P)}; "
      f"Bonferroni p < {thr_b:.2e}; null check p<0.01 {100*np.mean(P<0.01):.3f}%  p<1e-3 {100*np.mean(P<1e-3):.4f}%")
print(f"random keys with a counted test below Bonferroni: {100*fa:.2f}% (target <= 2.5%)")
if fa > 0.025: thr = min(thr, np.percentile(rmin, 1)); print(f"  -> random-key threshold (1st percentile of their minimum p): {thr:.2e}")
wmin = []
for si in range(1, len(SC)):
    mm = 1.0
    for b in blocks:
        a = b[3][si - 1]
        if a is None: continue
        for key in range(NREAL):
            cm, _ = counted_mask(b, key, excl=si, si=si)
            if cm.any(): mm = min(mm, float(a[key][cm].min()))
    wmin.append(mm)
wmin = np.sort(wmin); fires = int(np.sum(wmin < thr))
print(f"leave-one-out over 40 wrong clocks (real keys): {fires}/40 fire; lowest {', '.join(f'{x:.1e}' for x in wmin[:3])}")
if fires > 1: thr = min(thr, wmin[1]); print(f"  -> EMPIRICAL threshold {thr:.2e}")
o = np.argsort(P)[:TOP]
print("leading counted tests (real keys):")
for i in o:
    key, lab, k = meta[i]; print(f"  {P[i]:.2e}  {lab:12s} k={k:4d}  {names[key]}  {'PASSES' if P[i] < thr else ''}")
# masked-candidate rule (Test 26)
nm, flagged = 0, []
for key, lab, k, pv, i in masked_pool:
    if pv >= thr: continue
    b = [bb for bb in blocks if bb[0] == lab][0]; L = []; Lp = []
    for si, (a, f) in enumerate(zip(b[3], b[4]), 1):
        if a is None: continue
        s = a[key] < 1e-4; L += list(f[s]); Lp += list(a[key][s])
    L, Lp = np.array(L), np.array(Lp); near = np.abs(L - b[2][i]) < b[6]; nm += 1
    if near.any() and pv <= 1e-3 * Lp[near].min(): flagged.append((pv, lab, k, names[key], Lp[near].min()))
print(f"MASKED (Test 26): {nm} true tests below the threshold removed by line masks; masked candidates: {len(flagged)}")
for pv, lab, k, nmx, lm in sorted(flagged)[:10]: print(f"  MASKED CANDIDATE {pv:.1e} {lab} k={k} {nmx} (masking line {lm:.1e})")
print(f"final threshold {thr:.2e}; tests passing: {int(np.sum(P < thr))}")
