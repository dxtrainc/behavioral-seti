"""m1_diag_patch.py SRC DST -- post-hoc diagnostic (NOT registered): which tests give the max-T clock minima.
Copies an m1_fold_*.py, skips injections, records the argmin test of every max-T clock, dumps a table, exits."""
import sys
src, dst = sys.argv[1:3]; s = open(src).read()
def rep(o, n):
    global s; assert s.count(o) == 1, o[:70]; s = s.replace(o, n)
rep('    if not DRY: TASKS += [("inj"', '    if False: TASKS += [("inj"')
rep('''    mT = []
    for sj in range(len(SC), len(SC_ALL)):
        m_ = 1.0
        for q in RES:
            a_, _ = counted(q, sj, LALL[q])
            if a_: m_ = min(m_, min(x[3] for x in a_))
        mT.append(m_)''', '''    mT = []; ARG = []
    for sj in range(len(SC), len(SC_ALL)):
        m_ = 1.0; best = None; nbelow = 0; allb = []
        for q in RES:
            a_, _ = counted(q, sj, LALL[q])
            for x in a_:
                if x[3] < thr: nbelow += 1; allb.append(x)
                if x[3] < m_: m_ = x[3]; best = x
        mT.append(m_); ARG.append((sj, float(SC_ALL[sj]), best, nbelow, allb))''')
rep('''    if not DRY:
        say("INJECTIONS''', '''    import json as _json
    def tc_p(q, c, f):                                     # true-clock p at the harmonic nearest f, and whether that test is masked
        for c2, ks, p, fr in rot_items(q, 0):
            if c2 != c: continue
            i = int(np.argmin(np.abs(fr - f))); return int(ks[i]), float(p[i]), float(fr[i])
        return None, None, None
    rows = []
    for sj, sc, b, nb, allb in ARG:
        if b is None: continue
        q, c, k, pp, f = b; k0, p0, f0 = tc_p(q, c, f)
        Lr = LALL[q][0]; dmask = float(np.min(np.abs(Lr - f))) if len(Lr) else float("inf")
        rows.append(dict(sj=sj, sc=sc, series=f"{NAMES[VERS[q][0]]} {VERS[q][1]}", clock=c, k=k, p=pp, f_cpd=f,
                         period_h=24.0 / f, dist_int_cpd=abs(f - round(f)), nearest_40clock_line_cpd=dmask, tol=tol(q, "short"),
                         true_k=k0, true_p=p0, true_f=f0, n_below_thr=nb,
                         below=[(f"{NAMES[VERS[x[0]][0]]} {VERS[x[0]][1]}", x[1], x[2], x[3], x[4]) for x in sorted(allb, key=lambda z: z[3])[:10]]))
    rows.sort(key=lambda r: r["p"])
    _json.dump(rows, open(OUT.replace(".txt", "_diag.json"), "w"), indent=0)
    say("M1 DIAG (post-hoc, not registered): max-T clocks whose minimum beats the registered threshold, by minimum p")
    for r in rows:
        if r["p"] >= thr: break
        say(f"  sc {r['sc']:.5f} {r['series']:<24} {r['clock']:<6} k={r['k']:<5} f={r['f_cpd']:.5f} c/d ({r['period_h']:.3f} h) p={r['p']:.2e} "
            f"|f-int|={r['dist_int_cpd']:.4f} nearest 40-clock line {r['nearest_40clock_line_cpd']:.4f} (tol {r['tol']:.4f}); "
            f"true clock k={r['true_k']} f={r['true_f']:.5f} p={r['true_p']:.1e}; tests below thr {r['n_below_thr']}")
    sys.exit(0)
    if not DRY:
        say("INJECTIONS''')
open(dst, "w").write(s); print("wrote", dst)
