"""d6b_diag.py (from d6_diag.py part 1) -- POST-HOC, on D6b diagnostic (not registered; changes no decision) of the D6 registered cell run.
(1) Which tests give the max-T minima (20 lowest + 20 random clocks): cell, family, k, frequency.
(2) The -5 deg row's local-clock k=33 band (19.10 h, 1.2567 c/d): is it a line in uniform time, and in which rows?"""
import sys, os, math, importlib.util, numpy as np
from multiprocessing import Pool
os.chdir(os.path.expanduser("~/d6b")); os.environ["FOLD_KMAX"] = "300"
sys.argv = ["d6b_cells.py", "combhmiV_d6b.npz", "1", "/dev/null"]
spec = importlib.util.spec_from_file_location("m", "d6b_cells.py"); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
R = np.load("runs/reg_cells.npz", allow_pickle=True); MTc = R["MTc"]; SC_MT = R["SC_MT"]
cells = [(i, j) for i in range(m.NLAT) for j in range(m.NLON)]
def isvalid(ij): return m.prep(*ij) is not None
with Pool(40) as p: ok = p.map(isvalid, cells)
valid = [c for c, o in zip(cells, ok) if o]; assert len(valid) == MTc.shape[0], (len(valid), MTc.shape)
mins = MTc.min(0); order = np.argsort(mins); rng = np.random.default_rng(5)
pick = list(order[:20]) + list(rng.choice(order[20:], 20, replace=False))
def argmin_test(jm):
    ci = int(np.argmin(MTc[:, jm])); i, j = valid[ci]; g, y = m.prep(i, j); wrong = []
    for c_i, c in enumerate(m.CLK):                                    # rebuild the cell's 40-clock line list
        b = m.base_for(c, g, i)
        for si, s in enumerate(m.SC[1:], 1):
            P, Phi = m.spectrum(y, b * s); r, pp = m.ptests(P, Phi); sel = np.flatnonzero(pp < m.KEEP_P)
            wrong += [(si, c_i, int(m.KS[q]), float(pp[q]), float(m.KS[q] * s * m.rate_for(c, i))) for q in sel]
    L = m.lines(wrong); best = (1.0, None)
    for c in m.CLK:
        s = SC_MT[jm]; P, Phi = m.spectrum(y, m.base_for(c, g, i) * s); r, pp = m.ptests(P, Phi); f = m.KS * s * m.rate_for(c, i)
        cnt = ~m.orbital(f) & ~m.daynotch(f) & ~m.near_any(L, f)
        if cnt.any():
            q = np.flatnonzero(cnt)[np.argmin(pp[cnt])]
            if pp[q] < best[0]: best = (float(pp[q]), (c, int(m.KS[q]), float(f[q])))
    return jm, float(mins[jm]), (m.lat_of(i), (360 / m.NLON) * (j + 0.5)), best
with Pool(40) as p: res = p.map(argmin_test, pick)
print("(1) max-T minima: clock rank, min p, cell (lat, lon), family, k, frequency (c/d), period (h)")
for jm, mp, (la, lo), (pp, d) in sorted(res, key=lambda x: x[1]):
    c, k, f = d if d else ("-", 0, float("nan"))
    print(f"  #{int(np.searchsorted(np.sort(mins), mp)):4d} p {mp:.1e} (recomputed {pp:.1e}) lat {la:+5.1f} lon {lo:5.1f} {c:6s} k={k:3d} f={f:.5f} c/d ({24/f:6.2f} h)")
fr = np.array([d[2] for _, _, _, (pp, d) in res if d]); print("  frequencies rounded to 0.01 c/d:", sorted(set(np.round(fr, 2))))
