#!/usr/bin/env python3
"""Build ~/eovsa/partR_sweep_d1.py from partR_sweep.py (SENS_CURVES IMPL2 Addenda 1+3 sweep) for D1: full-year y2019s data,
the D1 Part R module (eovsa_scale_d1r), the REGISTERED D1 Part R threshold (1.0e-6, d1/A_reg_R.txt) and D1 Amendment 3's
calibration from the registered run (d1/R_calib.npz). Statistic, harmonics, amplitudes, trials unchanged."""
import os
B = os.path.expanduser("~/eovsa"); s = open(f"{B}/partR_sweep.py").read()
def rep(old, new):
    global s
    assert s.count(old) == 1, (s.count(old), old[:70]); s = s.replace(old, new)
rep('"""[SENSITIVITY SWEEP copy,', '"""[D1 copy: y2019s, eovsa_scale_d1r, registered D1 threshold 1.0e-6, D1 Amendment 3 calibration (d1/R_calib.npz)] [SENSITIVITY SWEEP copy,')
rep('exec(open(os.path.expanduser("~/eovsa/wobble.py")).read()', 'exec(open(os.path.expanduser("~/eovsa/wobble_aud.py")).read()')
rep('''sys.argv = ["eovsa_scale.py", RD, os.path.expanduser("~/radio/red"), "R"]; import eovsa_scale as E
THR = 1.1e-6; BSETS = E.BSETS''',
'''os.environ.pop("DRYRUN", None)
sys.argv = ["eovsa_scale_d1r.py", RD, os.path.expanduser("~/radio/red"), "R"]; import eovsa_scale_d1r as E
THR = 1.0e-6; BSETS = E.BSETS                                    # registered D1 Part R Bonferroni (9710 counted tests)
_Z = np.load(os.path.expanduser("~/eovsa/d1/R_calib.npz"))      # D1 Amendment 3: calibration of the REGISTERED run
CAL = {n: (_Z[f"pw_{n}"], len(_Z[f"pw_{n}"]), _Z[f"pw_{n}"][9], float(_Z[f"b_{n}"])) for _, n in BSETS}
def pcal(n, p):
    pw, N, p10, b = CAL[n]
    q = np.searchsorted(pw, p, side="right") / N if p >= p10 else (10 / N) * (p / p10) ** b
    return float(min(1.0, max(p, q)))''')
rep('out[n] = gdist.sf(np.sum(r[sel]), max(sel.sum(), 1)) < THR', 'out[n] = pcal(n, gdist.sf(np.sum(r[sel]), max(sel.sum(), 1))) < THR')
rep('''    print(f"series {NSER}; threshold {THR} (registered Part R); injection BEFORE the per-segment quadratic")''',
'''    print(f"series {NSER} per band {[int((np.asarray(D['BAND'])==k).sum()) for k in range(4)]} (registered run: [56, 54, 28, 26]); "
          f"threshold {THR} (registered D1 Part R) on the CALIBRATED scale (D1 Amendment 3); injection BEFORE the per-segment quadratic")''')
open(f"{B}/partR_sweep_d1.py", "w").write(s); print("built partR_sweep_d1.py")
