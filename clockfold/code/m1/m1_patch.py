"""M1 (M1_PREREG.txt): make a max-T copy of a registered fold script. Usage: m1_patch.py SRC DST"""
import sys
src, dst = sys.argv[1], sys.argv[2]; s = open(src).read()
def rep(o, n):
    global s
    assert s.count(o) == 1, (o[:60], s.count(o)); s = s.replace(o, n)
rep("DELTAS = SC[1:] - 1.0", "DELTAS = SC[1:] - 1.0\n"
    "import os as _os                                                                     # M1: 1,000 max-T clocks (seed 12)\n"
    "NMAXT = int(_os.environ.get('M1_NMAXT', '1000')); _r12 = np.random.default_rng(12)\n"
    "SC_MT = 1 + _r12.choice([-1, 1], NMAXT) * _r12.uniform(0.015, 0.025, NMAXT); SC_ALL = np.concatenate([SC, SC_MT])")
rep("ps = np.ones((len(SC), len(ks)))", "ps = np.ones((len(SC_ALL), len(ks)))")
rep("for si, sc in enumerate(SC): ps[si, sel] = spec_tests(y, BASE[c][ii] * sc, ks[sel], M)",
    "for si, sc in enumerate(SC_ALL): ps[si, sel] = spec_tests(y, BASE[c][ii] * sc, ks[sel], M)")
rep("fr = ks * SC[si] * RATE[c]; yield c, ks, ps[si], fr", "fr = ks * SC_ALL[si] * RATE[c]; yield c, ks, ps[si], fr")
rep("        d = 0.0 if si == 0 else DELTAS[si - 1]", "        if si > len(DELTAS): return                                     # M1: max-T clocks have no p-mode twin\n"
    "        d = 0.0 if si == 0 else DELTAS[si - 1]")
anchor = '''    if not DRY:
        say("INJECTIONS (5 random phases each; recovered = p < final threshold; smallest eps with 5/5 per series):")'''
mt = '''    # ---- M1 max-T (M1_PREREG.txt): max-T clocks scored on the true clock's counted set (line masks from the registered 40)
    mT = []
    for sj in range(len(SC), len(SC_ALL)):
        m_ = 1.0
        for q in RES:
            a_, _ = counted(q, sj, LALL[q])
            if a_: m_ = min(m_, min(x[3] for x in a_))
        mT.append(m_)
    mT = np.sort(mT); THR_MT = float(mT[int(round(0.01 * len(mT))) - 1])
    THR_DEC = min(THR_MT, thr) if fires > 1 else THR_MT          # capped by an empirical LOO threshold where one was set
    between = [x for x in kept if THR_DEC > x[3] >= thr]
    FW = float(np.mean(mT < thr)); NB = int(np.sum(mT < thr))
    np.save(OUT.replace(".txt", "_maxT_minp.npy"), mT)
    say(f"M1 MAX-T: {len(mT)} max-T clocks; 1st percentile of their min counted p = {THR_MT:.3e} (lowest {mT[0]:.1e}, median {np.median(mT):.1e}); "
        f"max-T decision threshold {THR_DEC:.3e}; registered final threshold {thr:.3e}; ratio {THR_DEC / thr:.2e}; N_eff = 0.01/thr_maxT = {0.01 / THR_MT:,.0f} vs {len(kept):,} counted tests; "
        f"true-clock tests between the two thresholds: {len(between)}" + ("" if not between else " (POST-HOC FLAGS, not detections: " +
        "; ".join(f"{NAMES[VERS[q][0]]} {VERS[q][1]} {c} k={k} p={pp:.2e}" for q, c, k, pp, f in between[:5]) + ")"))
    say(f"M1 EMPIRICAL FWER of the registered threshold: {NB} of {len(mT)} max-T clocks have a counted test below {thr:.3e} "
        f"({100 * FW:.1f}%; nominal 1%); max-T minima saved to {OUT.replace('.txt', '_maxT_minp.npy')}")
'''
rep(anchor, mt + anchor)
rep('''    np.savez(OUT.replace(".txt", ".npz"),''', '''    if not DRY:
        say("M1 INJECTIONS at the max-T threshold (same injection p-values): smallest eps with 5/5 per series")
        for c, k in INJ + ([("pmode", 4)] if PMODE else []):
            row = []
            for q in range(len(VERS)):
                best = None
                for eps in EPS:
                    pl = INJR.get((q, c, k), {}).get(eps)
                    if pl is None: continue
                    if sum(p < THR_DEC for p in pl) == 5: best = eps; break
                row.append(best)
            vals = [b for b in row if b is not None]
            say(f"  {c} k={k}: per series " + " ".join("-" if b is None else f"{b:.0e}" for b in row)
                + (f"; median {np.median(vals):.0e}, best {min(vals):.0e}" if vals else "; not reached"))
    np.savez(OUT.replace(".txt", ".npz"),''')
open(dst, "w").write(s); print("wrote", dst)
