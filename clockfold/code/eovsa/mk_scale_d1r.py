#!/usr/bin/env python3
"""Build ~/eovsa/eovsa_scale_d1r.py from eovsa_scale_d1.py: D1 Amendment 3 (Part R p-values calibrated against the pooled
wrong-clock tests, per band set). Part P is unchanged. Every replacement must match exactly once."""
import os
B = os.path.expanduser("~/eovsa"); s = open(f"{B}/eovsa_scale_d1.py").read()
def rep(old, new):
    global s
    assert s.count(old) == 1, (s.count(old), old[:80]); s = s.replace(old, new)
rep('"""[D1 copy, D1_PREREG Amendment 2:', '"""[D1 Amendment 3 copy: Part R p-values calibrated against the pooled wrong-clock tests per band set] [D1 copy, D1_PREREG Amendment 2:')
rep('''    kept = counted(0, lines(None))
    if not kept: print("[R] NO COUNTED TESTS: aborting Part R", flush=True); return
    thr = 0.01 / len(kept); Pv = np.array([x[3] for x in kept])
    print(f"[R] tests counted {len(kept)}; Bonferroni p < {thr:.1e}; null check p<0.01 {100*np.mean(Pv<0.01):.2f}%  p<1e-3 {100*np.mean(Pv<1e-3):.3f}%")
    for _, nm in BSETS:                                       # Amendment 3: null check per band set (reporting only)
        Pb = np.array([x[3] for x in kept if x[0] == nm])
        if len(Pb): print(f"    null check {nm:>5}: {len(Pb)} tests, p<0.01 {100*np.mean(Pb<0.01):.2f}%  p<1e-3 {100*np.mean(Pb<1e-3):.3f}%")
    for x in sorted(kept, key=lambda x: x[3])[:6]: print(f"    {x[0]:>5} GHz {x[1]:4s} k={x[2]:3d} period {24/x[4]:.2f} h  p {x[3]:.1e}  {'PASSES' if x[3] < thr else ''}")
    wmin = sorted(min(x[3] for x in counted(si, lines(si))) for si in range(1, len(SC))); fires = sum(w < thr for w in wmin)
    print(f"[R] leave-one-out calibration: {fires}/40 wrong clocks fire; lowest {', '.join(f'{w:.1e}' for w in wmin[:3])}")''',
'''    kept = counted(0, lines(None))
    if not kept: print("[R] NO COUNTED TESTS: aborting Part R", flush=True); return
    # ---- D1 Amendment 3: each nominal p is replaced by its calibrated value q = the fraction of the pooled wrong-clock tests
    # (same band set, each wrong clock with its own leave-one-out line mask, as counted) at or below p. Where fewer than 10
    # pooled tests lie at or below p, q follows a power law anchored at the 10th-lowest pooled p (p10) with the log-log slope
    # fitted on [p10, 1e-2]. q is never smaller than p (calibration can only make a test less significant).
    WT = {si: counted(si, lines(si)) for si in range(1, len(SC))}
    def calib(excl=None):
        C = {}
        for _, nm in BSETS:
            pw = np.sort(np.array([x[3] for si in WT if si != excl for x in WT[si] if x[0] == nm])); N = len(pw)
            p10 = pw[9]; g = np.logspace(np.log10(p10), -2, 20); Fg = np.searchsorted(pw, g, side="right") / N
            b = np.polyfit(np.log10(g), np.log10(Fg), 1)[0]; C[nm] = (pw, N, p10, b)
        return C
    def pcal(C, nm, p):
        pw, N, p10, b = C[nm]
        q = np.searchsorted(pw, p, side="right") / N if p >= p10 else (10 / N) * (p / p10) ** b
        return float(min(1.0, max(p, q)))
    CAL = calib()
    for _, nm in BSETS: print(f"[R] calibration {nm:>5}: {CAL[nm][1]} pooled wrong-clock tests, p10 {CAL[nm][2]:.1e}, tail slope {CAL[nm][3]:.3f}, "
                              f"q(1e-2) {pcal(CAL, nm, 1e-2):.2e}, q(1e-4) {pcal(CAL, nm, 1e-4):.2e}, q(1.1e-6) {pcal(CAL, nm, 1.1e-6):.2e}")
    np.savez(os.path.expanduser(f"~/eovsa/d1/R_calib{'_dry' if DRY else ''}.npz"),
             **{f"pw_{nm}": CAL[nm][0] for _, nm in BSETS}, **{f"b_{nm}": CAL[nm][3] for _, nm in BSETS})
    kept = [(n, c, k, pcal(CAL, n, p), f, p) for n, c, k, p, f in kept]          # x[3] = calibrated, x[5] = nominal
    thr = 0.01 / len(kept); Pv = np.array([x[3] for x in kept]); Pn = np.array([x[5] for x in kept])
    print(f"[R] tests counted {len(kept)}; Bonferroni p < {thr:.1e}; CALIBRATED null check p<0.01 {100*np.mean(Pv<0.01):.2f}%  p<1e-3 {100*np.mean(Pv<1e-3):.3f}%"
          f"  (nominal {100*np.mean(Pn<0.01):.2f}% / {100*np.mean(Pn<1e-3):.3f}%)")
    for _, nm in BSETS:                                       # Amendment 3: null check per band set (reporting only)
        Pb = np.array([x[3] for x in kept if x[0] == nm])
        if len(Pb): print(f"    calibrated null check {nm:>5}: {len(Pb)} tests, p<0.01 {100*np.mean(Pb<0.01):.2f}%  p<1e-3 {100*np.mean(Pb<1e-3):.3f}%")
    for x in sorted(kept, key=lambda x: x[3])[:6]: print(f"    {x[0]:>5} GHz {x[1]:4s} k={x[2]:3d} period {24/x[4]:.2f} h  p {x[3]:.1e} (nominal {x[5]:.1e})  {'PASSES' if x[3] < thr else ''}")
    wmin = []
    for si in range(1, len(SC)):                              # leave-one-out on the calibrated scale: clock si is calibrated without itself
        Ci = calib(si); wmin.append(min(pcal(Ci, x[0], x[3]) for x in WT[si]))
    wmin = sorted(wmin); fires = sum(w < thr for w in wmin)
    print(f"[R] leave-one-out calibration (calibrated scale): {fires}/40 wrong clocks fire; lowest {', '.join(f'{w:.1e}' for w in wmin[:3])}")''')
rep('''        if p >= thr or daynotch(f) or name not in LP: continue''', '''        if pcal(CAL, name, p) >= thr or daynotch(f) or name not in LP: continue''')
rep('''        print(f"[R] leading {lead[0]} GHz {lead[1]} k={lead[2]}, {lab}: p {gdist.sf(np.nansum(r), max(np.sum(np.isfinite(r)),1)):.1e}")''',
'''        pn = gdist.sf(np.nansum(r), max(np.sum(np.isfinite(r)),1)); print(f"[R] leading {lead[0]} GHz {lead[1]} k={lead[2]}, {lab}: p {pn:.1e} (nominal; calibration is full-span)")''')
rep('''hits[n] += gdist.sf(np.nansum(r), max(np.sum(np.isfinite(r)), 1)) < thr''', '''hits[n] += pcal(CAL, n, gdist.sf(np.nansum(r), max(np.sum(np.isfinite(r)), 1))) < thr''')
open(f"{B}/eovsa_scale_d1r.py", "w").write(s); print("built eovsa_scale_d1r.py")
