"""d6_patch_disc.py SRC DST -- build d6_disc.py from sdo/fold_dop_disc.py (Test 17) per D6_PREREG.txt C1-C4."""
import sys
src, dst = sys.argv[1:3]; s = open(src).read()
def rep(o, n):
    global s
    assert s.count(o) == 1, "NO UNIQUE MATCH:\n" + o[:200]
    s = s.replace(o, n)

rep('"""HMI DOPPLERGRAM disc-mean search (DOPPLER_PREREG.txt),',
    '"""D6 (D6_PREREG.txt): disc part = fold_dop_disc.py (Test 17) + C1 mean-removed fold, C2 solar-day notch, C3 max-T (1,000\n'
    'clocks, default_rng(12)), C4 seeded dry runs (DRYRUN=1 D6_DRYSEED=n); injections 5 phases, p-values saved (D6_NOINJ=1 skips).\n'
    'Usage: d6_disc.py COMBINED.npz OUT.npz\nBase: HMI DOPPLERGRAM disc-mean search (DOPPLER_PREREG.txt),')
rep('''import math, sys, numpy as np
Z = np.load(sys.argv[1] if len(sys.argv) > 1 else "comb1700_all.npz");''',
    '''import math, sys, os, numpy as np
OUTP = sys.argv[2] if len(sys.argv) > 2 else "d6_disc.npz"
Z = np.load(sys.argv[1] if len(sys.argv) > 1 else "comb1700_all.npz");''')
rep('''_U = np.random.default_rng(99).uniform(0, 1, _dix.max() + 1)[_dix]''',
    '''DRYSEED = int(_o.environ.get("D6_DRYSEED", "1")); _U = np.random.default_rng(DRYSEED).uniform(0, 1, _dix.max() + 1)[_dix]''')
rep('''print("DRYRUN: every clock gets a random phase per UT day (null by construction)", flush=True)''',
    '''print(f"DRYRUN seed {DRYSEED}: every clock gets a random phase per UT day (null by construction)", flush=True)''')
rep('''rng = np.random.default_rng(11); SC = np.concatenate([[1.0], 1 + rng.choice([-1, 1], 40) * rng.uniform(0.015, 0.025, 40)])''',
    '''rng = np.random.default_rng(11); SC = np.concatenate([[1.0], 1 + rng.choice([-1, 1], 40) * rng.uniform(0.015, 0.025, 40)])
NMT = int(_o.environ.get("D6_NMAXT", "1000")); _r12 = np.random.default_rng(12)                          # C3 (as M1)
SC_MT = 1 + _r12.choice([-1, 1], NMT) * _r12.uniform(0.015, 0.025, NMT)
DRY = _o.environ.get("DRYRUN") == "1"''')
rep('''        S = np.bincount(np.floor(ph[keep] * M).astype(np.int64), weights=yy[keep], minlength=Phi * M)''',
    '''        yk = yy[keep]; yk = yk - yk.mean()                                                                # C1
        S = np.bincount(np.floor(ph[keep] * M).astype(np.int64), weights=yk, minlength=Phi * M)''')
rep('''def orbital(f): n = round(f * SIDDAY); return n >= 1 and abs(f - n / SIDDAY) < max(TOL, NOTCH)''',
    '''def orbital(f): n = round(f * SIDDAY); return n >= 1 and abs(f - n / SIDDAY) < max(TOL, NOTCH)
def daynotch(f): return f >= 0.5 and abs(f - round(f)) < TOL                                                   # C2
def counted(f, L): return not orbital(f) and not daynotch(f) and not (len(L) and np.min(np.abs(L - f)) < TOL)''')
rep('''kept = [(c, k, p, f) for c in RATE for k, p, f in allres[c][0] if not orbital(f) and not (len(L) and np.min(np.abs(L - f)) < TOL)]''',
    '''kept = [(c, k, p, f) for c in RATE for k, p, f in allres[c][0] if counted(f, L)]
nday = sum(1 for c in RATE for k, p, f in allres[c][0] if daynotch(f) and not orbital(f))''')
rep('''print(f"Dopplergram disc mean, orbital signal removed: {len(t)} frames; {len(kept)} tests counted; Bonferroni p < {thr:.2e}; null p<0.01 {100*np.mean(P<0.01):.2f}%")''',
    '''print(f"Dopplergram disc mean, orbital signal removed: {len(t)} frames; {len(kept)} tests counted ({nday} removed by the C2 solar-day notch); Bonferroni p < {thr:.2e}; null p<0.01 {100*np.mean(P<0.01):.2f}%, p<1e-3 {100*np.mean(P<1e-3):.3f}%")''')
rep('''    Lj = lines(sj); mp = min([p for c in RATE for k, p, f in allres[c][sj] if not orbital(f) and not (len(Lj) and np.min(np.abs(Lj - f)) < TOL)] + [1])
    fires += mp < thr
print(f"leave-one-out calibration: {fires}/40 wrong clocks fire")''',
'''    Lj = lines(sj); mp = min([p for c in RATE for k, p, f in allres[c][sj] if counted(f, Lj)] + [1])
    fires += mp < thr; wmin.append(mp)
print(f"leave-one-out calibration: {fires}/40 wrong clocks fire")
wmin = np.sort(np.array(wmin)); thr_emp = min(thr, wmin[1]); thr_reg = thr_emp if fires > 1 else thr
mT = np.sort([min([p for c in RATE for k, p, f in tests(c, s) if counted(f, L)] + [1.0]) for s in SC_MT])       # C3
THR_MT = float(mT[max(int(round(0.01 * NMT)) - 1, 0)]); THR_DEC = min(THR_MT, thr_emp) if fires > 1 else THR_MT
truemin = float(P.min()); rank = int(np.sum(mT < truemin)); nH = 0
for j_, p_ in enumerate(np.sort(P)):
    if p_ <= min(0.01 / (len(P) - j_), THR_DEC): nH += 1
    else: break
print(f"D6 THRESHOLDS: registered rule {thr_reg:.3e} ({'empirical' if fires > 1 else 'Bonferroni'}; {fires}/40 fire; wrong-clock minima {', '.join(f'{x:.1e}' for x in wmin[:3])}); "
      f"max-T {THR_MT:.3e} (lowest {mT[0]:.1e}, median {np.median(mT):.1e}); DECISION {THR_DEC:.3e}; true-clock min counted p {truemin:.3e} (rank {rank} of {NMT}); "
      f"passing: decision {int(np.sum(P < THR_DEC))}, Bonferroni {int(np.sum(P < thr))}, Holm {nH}; max-T clocks below the registered threshold {int(np.sum(mT < thr_reg))}/{NMT}", flush=True)
np.savez_compressed(OUTP, P=P, meta=np.array([f"{c},{k}" for c, k, p, f in kept]), wmin=wmin, thr=thr, thr_emp=thr_emp, thr_reg=thr_reg, fires=fires,
                    mT=mT, THR_MT=THR_MT, THR_DEC=THR_DEC, truemin=truemin, rank=rank, SC=SC, SC_MT=SC_MT, dry=DRY, dryseed=DRYSEED if DRY else -1)
if DRY or _o.environ.get("D6_NOINJ") == "1": sys.exit(0)
INJ = []''')
rep('''fires = 0
for sj in range(1, len(SC)):''', '''fires = 0; wmin = []
for sj in range(1, len(SC)):''')
rep('''    for eps in [float(e) for e in _o.environ.get("FOLD_EPS", "0.03,0.1,0.3,1").split(",")]:
        hit = 0
        for _ in range(10):
            xi = orbfit(x0 + eps * np.sign(np.sin(2 * math.pi * kinj * BASE[c] + r2.uniform(0, 2 * math.pi))))
            yi = {10.0: xi - runmean(t, xi, 10.0), 1.0: xi - runmean(t, xi, 1.0)}
            hit += tests(c, 1.0, y=yi, only=kinj)[0][1] < thr
        print(f"  injection {eps:g} m/s square wave (before the orbital fit) at {c} k={kinj} ({24/(kinj*RATE[c]):.1f} h): recovered {hit}/10", flush=True)''',
'''    for eps in [float(e) for e in _o.environ.get("FOLD_EPS", "0.01,0.03,0.1,0.3,1").split(",")]:
        ps_ = []
        for _ in range(5):
            xi = orbfit(x0 + eps * np.sign(np.sin(2 * math.pi * kinj * BASE[c] + r2.uniform(0, 2 * math.pi))))
            yi = {10.0: xi - runmean(t, xi, 10.0), 1.0: xi - runmean(t, xi, 1.0)}
            ps_.append(float(tests(c, 1.0, y=yi, only=kinj)[0][1]))
        INJ.append((c, kinj, eps, ps_)); ps_ = np.array(ps_)
        print(f"  injection {eps:g} m/s square wave (before the orbital fit) at {c} k={kinj} ({24/(kinj*RATE[c]):.1f} h): "
              f"recovered at DECISION {int(np.sum(ps_ < THR_DEC))}/5, at registered {int(np.sum(ps_ < thr_reg))}/5", flush=True)
np.save(OUTP.replace(".npz", "_inj.npy"), np.array(INJ, dtype=object), allow_pickle=True)''')
open(dst, "w").write(s); print("wrote", dst)
