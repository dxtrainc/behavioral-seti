"""d6_patch_cells.py SRC DST -- build d6_cells.py from sdo/fold_dop_cells.py (Test 17) per D6_PREREG.txt C1-C4.
Every replacement is asserted to match exactly once."""
import sys
src, dst = sys.argv[1:3]; s = open(src).read()
def rep(o, n):
    global s
    assert s.count(o) == 1, "NO UNIQUE MATCH:\n" + o[:200]
    s = s.replace(o, n)

rep('"""HMI DOPPLERGRAM cell search (DOPPLER_PREREG.txt), from fold_fine.py.',
    '"""D6 (D6_PREREG.txt): HMI Dopplergram cells 2010-2025 = fold_dop_cells.py (Test 17) + C1 mean-removed fold, C2 solar-day\n'
    'notch, C3 permutation max-T (1,000 clocks, default_rng(12)), C4 seeded dry runs (DRYRUN=1 D6_DRYSEED=n); per-year rotation\n'
    'control (G4); injections 12 cells x 5 phases with all p-values saved (D6_NOINJ=1 skips them).\n'
    'Base: HMI DOPPLERGRAM cell search (DOPPLER_PREREG.txt), from fold_fine.py.')
# C4: seeded dry runs
rep('UDAY = np.random.default_rng(99).uniform(0, 1, _dix.max() + 1)[_dix]',
    'DRYSEED = int(os.environ.get("D6_DRYSEED", "1")); UDAY = np.random.default_rng(DRYSEED).uniform(0, 1, _dix.max() + 1)[_dix]')
rep('print("DRYRUN: every clock gets a random phase per UT day (null by construction)", flush=True)',
    'print(f"DRYRUN seed {DRYSEED}: every clock gets a random phase per UT day (null by construction)", flush=True)')
# C3: max-T clocks
rep('J = np.concatenate([np.arange(-60, -4), np.arange(5, 61)])\nTOL = ',
    'NMT = int(os.environ.get("D6_NMAXT", "1000")); _r12 = np.random.default_rng(12)                        # C3 (as M1)\n'
    'SC_MT = 1 + _r12.choice([-1, 1], NMT) * _r12.uniform(0.015, 0.025, NMT)\n'
    'J = np.concatenate([np.arange(-60, -4), np.arange(5, 61)])\nTOL = ')
# C1: mean removed in the fold
rep('    S = np.bincount(np.floor(ph[keep] * M).astype(np.int64), weights=y[keep], minlength=Phi * M)\n    return np.abs',
    '    yk = y[keep]; yk = yk - yk.mean()                                                                  # C1\n'
    '    S = np.bincount(np.floor(ph[keep] * M).astype(np.int64), weights=yk, minlength=Phi * M)\n    return np.abs')
# masks shared by the job and the main program (orbital, C2 solar-day notch, wrong-clock lines)
rep('def cell_job(ij):',
    'def orbital(f): n = np.round(f * SIDDAY); return (n >= 1) & (np.abs(f - n / SIDDAY) < TOL)\n'
    'def daynotch(f): f = np.asarray(f, float); return (f >= 0.5) & (np.abs(f - np.round(f)) < TOL)       # C2\n'
    'def lines(wr, exclude=None): return np.array(sorted(f for si, ci, k, p, f in wr if p < LINE_P and si != exclude))\n'
    'def near_any(L, f):\n'
    '    if not len(L): return np.zeros(len(f), bool)\n'
    '    i = np.searchsorted(L, f); lo = L[np.clip(i - 1, 0, len(L) - 1)]; hi = L[np.clip(i, 0, len(L) - 1)]\n'
    '    return np.minimum(np.abs(f - lo), np.abs(hi - f)) < TOL\n'
    'def cell_job(ij):')
rep('''                sel = np.flatnonzero(p < KEEP_P)
                wrong += [(si, ci, int(KS[q]), float(p[q]), float(KS[q] * s * rate_for(c, i))) for q in sel]
    return ij, true, wrong''',
'''                sel = np.flatnonzero(p < KEEP_P)
                wrong += [(si, ci, int(KS[q]), float(p[q]), float(KS[q] * s * rate_for(c, i))) for q in sel]
    L = lines(wrong); mt = np.ones(NMT)                        # C3: max-T clocks on the true clock's counted set
    for ci, c in enumerate(CLK):
        b = base_for(c, g, i)
        for jm, s in enumerate(SC_MT):
            P, Phi = spectrum(y, b * s); r, p = ptests(P, Phi); f = KS * s * rate_for(c, i)
            cnt = ~orbital(f) & ~daynotch(f) & ~near_any(L, f)
            if cnt.any(): mt[jm] = min(mt[jm], float(p[cnt].min()))
    return ij, true, wrong, mt''')
rep('''    valid = [(ij, tr, w) for ij, tr, w in out if tr is not None]''',
    '''    MTc = np.array([mt for ij, tr, w, mt in out if tr is not None]); valid = [(ij, tr, w) for ij, tr, w, mt in out if tr is not None]''')
rep('''    if pr is None: return ij, None, []''', '''    if pr is None: return ij, None, [], None''')
rep('''    def orbital(f): n = np.round(f * SIDDAY); return (n >= 1) & (np.abs(f - n / SIDDAY) < TOL)
    def lines(wr, exclude=None): return np.array(sorted(f for si, ci, k, p, f in wr if p < LINE_P and si != exclude))
''', '')
rep('''            keep = ~orbital(fkc) & ~near; nall += len(KS)''', '''            keep = ~orbital(fkc) & ~daynotch(fkc) & ~near; nall += len(KS); nday += int((daynotch(fkc) & ~orbital(fkc)).sum())''')
rep('''    print(f"tests: {nall} total, {len(P)} counted after masking ({100*(1-len(P)/nall):.1f}% masked); Bonferroni p < {thr:.2e}")''',
    '''    print(f"tests: {nall} total, {len(P)} counted after masking ({100*(1-len(P)/nall):.1f}% masked; {nday} by the C2 solar-day notch); Bonferroni p < {thr:.2e}")''')
rep('''    kept_p, kept_meta, nall = [], [], 0''', '''    kept_p, kept_meta, nall, nday = [], [], 0, 0''')
# LOO and wrong-clock minima also skip the solar-day notch
rep('''                if orbital(np.array([f]))[0]: continue
                if len(L) and np.min(np.abs(L - f)) < TOL: continue''',
    '''                if orbital(np.array([f]))[0] or daynotch([f])[0]: continue
                if len(L) and np.min(np.abs(L - f)) < TOL: continue''')
rep('''                if si != sj or orbital(np.array([f]))[0] or (len(L) and np.min(np.abs(L - f)) < TOL): continue''',
    '''                if si != sj or orbital(np.array([f]))[0] or daynotch([f])[0] or (len(L) and np.min(np.abs(L - f)) < TOL): continue''')
# thresholds: registered rule, max-T, decision (C3); saved with everything needed for G1/G2
rep('''    wmin = np.sort(np.array(wmin)); thr_emp = min(thr, wmin[1])
    print(f"wrong-clock minima (sorted, first 5): {', '.join(f'{x:.1e}' for x in wmin[:5])}; EMPIRICAL threshold {thr_emp:.2e} (Bonferroni {thr:.2e})")''',
'''    wmin = np.sort(np.array(wmin)); thr_emp = min(thr, wmin[1])
    print(f"wrong-clock minima (sorted, first 5): {', '.join(f'{x:.1e}' for x in wmin[:5])}; EMPIRICAL threshold {thr_emp:.2e} (Bonferroni {thr:.2e})")
    thr_reg = thr_emp if fires > 1 else thr                                    # the registered rule (MULTIPLICITY item 1)
    mT = np.sort(MTc.min(0)); THR_MT = float(mT[max(int(round(0.01 * NMT)) - 1, 0)])
    THR_DEC = min(THR_MT, thr_emp) if fires > 1 else THR_MT                     # C3
    truemin = float(P.min()); rank = int(np.sum(mT < truemin))
    nH = 0
    for j_, p_ in enumerate(np.sort(P)):                                        # Holm, each step capped by the decision threshold
        if p_ <= min(ALPHA / (len(P) - j_), THR_DEC): nH += 1
        else: break
    print(f"D6 THRESHOLDS: registered rule {thr_reg:.3e} ({'empirical' if fires > 1 else 'Bonferroni'}; {fires}/40 fire); max-T {THR_MT:.3e} "
          f"({NMT} clocks: lowest {mT[0]:.1e}, median {np.median(mT):.1e}); DECISION {THR_DEC:.3e}; true-clock min counted p {truemin:.3e} "
          f"(rank {rank} of {NMT} max-T minima); passing: decision {int(np.sum(P < THR_DEC))}, Bonferroni {int(np.sum(P < thr))}, Holm {nH}; "
          f"max-T clocks below the registered threshold {int(np.sum(mT < thr_reg))}/{NMT}", flush=True)''')
rep('''                        wmin=wmin, thr=thr, thr_emp=thr_emp, SC=SC)''',
    '''                        wmin=wmin, thr=thr, thr_emp=thr_emp, SC=SC, fires=fires, thr_reg=thr_reg, mT=mT, MTc=MTc, THR_MT=THR_MT,
                        THR_DEC=THR_DEC, truemin=truemin, rank=rank, SC_MT=SC_MT, dry=DRY, dryseed=DRYSEED if DRY else -1)''')
rep('''np.savez_compressed(SRC.rstrip("/") + "_foldresults.npz",''', '''np.savez_compressed(OUTP,''')
rep('''SRC = sys.argv[1]; NPROC = int(sys.argv[2]) if len(sys.argv) > 2 else 32''',
    '''SRC = sys.argv[1]; NPROC = int(sys.argv[2]) if len(sys.argv) > 2 else 32
OUTP = sys.argv[3] if len(sys.argv) > 3 else SRC.rstrip("/") + "_d6cells.npz"''')
# G4 positive control per year (raw velocity; clock-free)
rep('''        if co: print(f"  lat {lat_of(i):+6.1f}: {np.median(co) / 1e3 / math.cos(math.radians(lat_of(i))):+.3f} km/s ({len(co)} cells)")''',
'''        if co: print(f"  lat {lat_of(i):+6.1f}: {np.median(co) / 1e3 / math.cos(math.radians(lat_of(i))):+.3f} km/s ({len(co)} cells)")
    if os.environ.get("D6_NOPOSCTL") != "1":
        yr = np.floor(2010 + t / 365.25).astype(int); eqrows = [i for i in range(NLAT) if abs(lat_of(i)) < 10]
        def eqrot(sel):
            co = []
            for i in eqrows:
                for j in range(NLON):
                    v_, m_ = series(i, j); gg = np.isfinite(v_) & np.isfinite(m_) & sel
                    if gg.sum() < 0.1 * sel.sum(): continue
                    cmd = np.radians(((360.0 / NLON) * (j + 0.5) - Z["crln"][gg] + 180.0) % 360.0 - 180.0)
                    A = np.stack([np.ones(gg.sum()), np.sin(cmd)], 1); co.append(np.linalg.lstsq(A, v_[gg], rcond=None)[0][1] / math.cos(math.radians(lat_of(i))))
            return np.median(co) / 1e3 if co else float("nan")
        pooled = eqrot(np.ones(N, bool)); bad = []
        print(f"G4 positive control (equatorial rows |lat| < 10): pooled {pooled:+.4f} km/s; per year (must be within 1%):")
        for y_ in np.unique(yr):
            v1 = eqrot(yr == y_); dev = 100 * (v1 / pooled - 1); bad += [int(y_)] if abs(dev) > 1 else []
            print(f"  {y_}: {v1:+.4f} km/s ({dev:+.2f}%){'  OUTSIDE 1%' if abs(dev) > 1 else ''}", flush=True)
        print(f"G4: {'PASSED' if not bad else 'FAILED for ' + str(bad)}", flush=True)''')
# injections: 5 phases per cell, every p saved; skipped with D6_NOINJ=1
rep('''    rng2 = np.random.default_rng(7); picks = [valid[q][0] for q in rng2.choice(len(valid), 12, replace=False)]''',
    '''    if DRY or os.environ.get("D6_NOINJ") == "1": print(f"total {time.time()-t0:.0f} s"); sys.exit(0)
    rng2 = np.random.default_rng(7); picks = [valid[q][0] for q in rng2.choice(len(valid), 12, replace=False)]; INJ = []''')
rep('''        for eps in [float(e) for e in os.environ.get("FOLD_EPS", "1,3,10,30").split(",")]:
            hit = 0
            for (i, j) in picks:
                ba = base_all(c, i); sq = eps * np.sign(np.sin(2 * math.pi * kinj * ba + rng2.uniform(0, 2 * math.pi)))
                g, y = prep(i, j, inj=sq); b = ba[g]
                Pw, Phi = spectrum(y, b); r, p = ptests(Pw, Phi); hit += p[mi] < thr
            print(f"  {eps:g} m/s: recovered in {hit}/12", flush=True)''',
'''        for eps in [float(e) for e in os.environ.get("FOLD_EPS", "0.3,1,3,10,30").split(",")]:
            ps_ = []
            for (i, j) in picks:
                for ph_ in range(5):
                    ba = base_all(c, i); sq = eps * np.sign(np.sin(2 * math.pi * kinj * ba + rng2.uniform(0, 2 * math.pi)))
                    g, y = prep(i, j, inj=sq); b = ba[g]
                    Pw, Phi = spectrum(y, b); r, p = ptests(Pw, Phi); ps_.append(float(p[mi]))
            INJ.append((c, kinj, eps, ps_)); ps_ = np.array(ps_)
            print(f"  {eps:g} m/s: recovered at DECISION {int(np.sum(ps_ < THR_DEC))}/60, at registered {int(np.sum(ps_ < thr_reg))}/60", flush=True)
    np.save(OUTP.replace(".npz", "_inj.npy"), np.array(INJ, dtype=object), allow_pickle=True)''')
open(dst, "w").write(s); print("wrote", dst)
