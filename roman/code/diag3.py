import os, glob, numpy as np, roman_datamodels as rdm, warnings; warnings.filterwarnings("ignore")
H = os.path.expanduser("~/roman/cal/")
def mad(a): return 1.4826 * np.nanmedian(np.abs(a - np.nanmedian(a)))
for det in ("08", "01"):
    A = rdm.open(H + "r0105402002001003027_0001_wfi%s_f146_cal.asdf" % det); B = rdm.open(H + "r0105402002001003027_0002_wfi%s_f146_cal.asdf" % det)
    a = np.array(A.data, dtype=np.float64); b = np.array(B.data, dtype=np.float64); ea = np.array(A.err, dtype=np.float64); eb = np.array(B.err, dtype=np.float64)
    vp = np.array(A.var_poisson, dtype=np.float64); dqa = np.array(A.dq); dqb = np.array(B.dq)
    ok = np.isfinite(a) & np.isfinite(b) & ((dqa & 3) == 0) & ((dqb & 3) == 0) & np.isfinite(ea) & np.isfinite(eb) & (ea > 0)
    d = b - a; s = 0.5 * (a + b); print("detector", det, "| usable pixel fraction %.3f | global flux ratio b/a %.4f" % (ok.mean(), np.nanmedian(b[ok] / a[ok])))
    print("   gain-type header values:", {k: str(v)[:60] for k, v in A.meta.items() if k in ("statistics",)}, "| ref files:", {k: str(v)[:50] for k, v in A.meta.ref_file.items() if k in ("gain", "readnoise", "flat")})
    print("   signal DN/s      pixels    noise from pair diff   file err    ratio    Poisson part of err   jump-flagged frac")
    for lo, hi in ((10, 20), (20, 30), (30, 50), (50, 100), (100, 200), (200, 400), (400, 800), (800, 1600), (1600, 5000)):
        m = ok & (s >= lo) & (s < hi)
        if m.sum() < 500: continue
        emp = mad(d[m]) / np.sqrt(2); fe = np.median(np.sqrt(0.5 * (ea[m] ** 2 + eb[m] ** 2)))
        print("   %5d-%-5d  %9d        %8.3f         %8.3f   %6.2f       %8.3f            %.2f" % (lo, hi, m.sum(), emp, fe, emp / fe, np.median(np.sqrt(vp[m])), np.mean((dqa[m] & 4) != 0)))
    # the same after removing the global ratio and restricted to pixels with no jump flag in either
    m0 = ok & ((dqa & 4) == 0) & ((dqb & 4) == 0); print("   pixels with no jump flag in either exposure: %.3f of usable" % (m0.sum() / ok.sum()))
    for lo, hi in ((20, 30), (100, 200), (400, 800)):
        m = m0 & (s >= lo) & (s < hi)
        if m.sum() > 300: print("      %d-%d: n %d noise %.3f file err %.3f" % (lo, hi, m.sum(), mad(d[m]) / np.sqrt(2), np.median(ea[m])))
    print("   exposure:", {k: str(v)[:70] for k, v in A.meta.exposure.items() if k in ("read_pattern", "nresultants", "frame_time", "effective_exposure_time")})
    print("   cal_logs tail:", [str(x)[:160] for x in list(A.meta.cal_logs)[-6:]])
