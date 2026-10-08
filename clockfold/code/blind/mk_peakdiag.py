"""Build ~/blind/peakdiag_disc.py: the fold_disc16 machinery (from fold_disc16_checks4_B4.py) up to the folds, then a
diagnostic for a masked test: the masking wrong-clock lines (clock, scale index, k', offset in resolution elements, p)
and a fine scan of the true clock's scale around 1 (offset of the power peak, in resolution elements)."""
s = open("/home/dxtra/blind/fold_disc16_checks4_B4.py").read()
head = s[:s.index("tm = 0.5 * (t[0] + t[-1])")]
diag = '''
import os as _o2
_s.path.insert(0, _o2.path.expanduser('~/blind')); from peakrule import verdict
SPAN = t[-1] - t[0]
def peakdiag(cc, kk, W):
    f0 = kk * RATE[cc]
    P0 = tests(cc, 1.0, only=kk)[0][1]; DL = []
    print(f"== {cc} k={kk} ({24/f0:.4f} h); p {P0:.1e}; resolution element 1/span = {1/SPAN:.3e} c/d", flush=True)
    for c in RATE:
        for si in range(1, len(SC)):
            for k, p, f in allres[c][si]:
                if p < 1e-4 and abs(f - f0) < TOL:
                    DL.append((f - f0) * SPAN)
                    print(f"   masking line: {c:5s} wrong #{si:2d} (x{SC[si]:.4f}) k'={k:4d}  offset {(f - f0) * SPAN:+.3f} res  p {p:.1e}", flush=True)
    y = Y[W]; dgrid = np.arange(-1.0, 1.0001, 0.01); pw = []
    for d in dgrid:
        sc = 1 + d / (SPAN * f0); pw.append(abs(np.mean(y * np.exp(-2j * np.pi * kk * sc * BASE[cc])))**2)
    pw = np.array(pw); i = int(np.argmax(pw))
    # parabolic refinement
    if 0 < i < len(pw) - 1:
        a, b, c3 = pw[i - 1], pw[i], pw[i + 1]; di = 0.5 * (a - c3) / (a - 2 * b + c3)
    else: di = 0.0
    print(f"   fine scan: peak at {dgrid[i] + di * 0.01:+.4f} res; power at 0 / peak = {pw[100] / pw[i]:.3f}", flush=True)
    r_, sg, ok, why = verdict(P0, 112, dgrid[i] + di * 0.01, DL); print(f"   AMENDMENT 3: {'PEAK CANDIDATE' if ok else 'not a candidate'} ({why})", flush=True)
for item in _o2.environ["PEAKS"].split(";"):
    cc, kk = item.split(","); kk = int(kk); peakdiag(cc, kk, 1.0 if kk * RATE[cc] >= 1.0 else 10.0)
'''
open("/home/dxtra/blind/peakdiag_disc.py", "w").write(head + diag); print("ok")
