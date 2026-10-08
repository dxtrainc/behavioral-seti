"""Build ~/blind/peaksim_disc.py: false-alarm calibration of Amendment 3 on REAL AIA 1700 16-yr disc data. Each trial
adds a STATIONARY sinusoid (no clock) at a random frequency in the tested range, strong enough to pass the threshold;
every true-clock test within the mask window (2/span) of it that passes the threshold and is masked by a wrong-clock
line is put through the peak-frequency rule. A PEAK CANDIDATE there is a false alarm (the line belongs to no clock)."""
s = open("/home/dxtra/blind/fold_disc16_checks4_B4.py").read()
head = s[:s.index("allres = {c: [tests(c, s) for s in SC] for c in RATE}")]
sim = '''
import os as _o2
from multiprocessing import Pool
_s.path.insert(0, _o2.path.expanduser("~/blind")); from peakrule import verdict
SPAN = t[-1] - t[0]; THR = float(_o2.environ.get("THR", "2.7e-6")); NTRIAL = int(_o2.environ.get("NTRIAL", "200")); EPS = float(_o2.environ.get("EPS", "1e-4"))
FMIN, FMAX = 1 / 3.5, 512 * max(RATE.values())
def trial(i):
    rr = np.random.default_rng(1000 + i); fl = rr.uniform(FMIN, FMAX); ph = rr.uniform(0, 2 * np.pi)
    xi = orbfit(x0 + EPS * np.sin(2 * np.pi * fl * t + ph)); yi = {10.0: xi - runmean(t, xi, 10.0), 1.0: xi - runmean(t, xi, 1.0)}
    out = []
    if orbital(fl): return i, fl, "orbital notch", out
    for c in RATE:
        for k in range(max(8, int(fl / RATE[c]) - 1), min(512, int(fl / RATE[c]) + 2) + 1):
            f0 = k * RATE[c]
            if abs(f0 - fl) >= TOL: continue
            p0 = tests(c, 1.0, y=yi, only=k)[0][1]
            if p0 >= THR: continue
            DL = []
            for c2 in RATE:
                for sc in SC[1:]:
                    kc = int(round(f0 / (RATE[c2] * sc)))
                    for k2 in (kc - 1, kc, kc + 1):
                        f2 = k2 * sc * RATE[c2]
                        if 8 <= k2 <= 512 and abs(f2 - f0) < TOL and tests(c2, sc, y=yi, only=k2)[0][1] < 1e-4: DL.append((f2 - f0) * SPAN)
            if not DL: out.append((c, k, p0, "COUNTED (not masked)", (fl - f0) * SPAN)); continue
            W = 1.0 if f0 >= 1.0 else 10.0; y = yi[W]; dg = np.arange(-1.0, 1.0001, 0.01)
            pw = np.array([abs(np.mean(y * np.exp(-2j * np.pi * k * (1 + d / (SPAN * f0)) * BASE[c])))**2 for d in dg]); j = int(np.argmax(pw))
            dj = 0.5 * (pw[j-1] - pw[j+1]) / (pw[j-1] - 2 * pw[j] + pw[j+1]) if 0 < j < len(dg) - 1 else 0.0
            r_, sg, ok, why = verdict(p0, 112, dg[j] + 0.01 * dj, DL)
            out.append((c, k, p0, ("PEAK CANDIDATE" if ok else "masked, rejected") + " | " + why, (fl - f0) * SPAN))
    return i, fl, "", out
with Pool(int(_o2.environ.get("NPROC", "16"))) as pool:
    res = pool.map(trial, range(NTRIAL))
nm = nf = nc = 0
for i, fl, note, out in res:
    for c, k, p0, v, off in out:
        nm += v.startswith("masked") or v.startswith("PEAK"); nf += v.startswith("PEAK"); nc += v.startswith("COUNTED")
        print(f"trial {i:3d} line {fl:.5f} c/d -> {c:5s} k={k:3d} (line at {off:+.3f} res) p {p0:.1e}: {v}", flush=True)
print(f"SUMMARY: {NTRIAL} stationary lines (eps {EPS:g}); true-clock tests past {THR:g} near them: {nm} masked "
      f"({nf} PEAK CANDIDATE = false alarms of Amendment 3), {nc} counted (a false alarm of the ORIGINAL rule)", flush=True)
'''
open("/home/dxtra/blind/peaksim_disc.py", "w").write(head + sim); print("ok")
