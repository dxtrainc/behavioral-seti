"""d6_diag.py -- POST-HOC diagnostic (not registered; changes no decision) of the D6 registered cell run.
(1) Which tests give the max-T minima (20 lowest + 20 random clocks): cell, family, k, frequency.
(2) The -5 deg row's local-clock k=33 band (19.10 h, 1.2567 c/d): is it a line in uniform time, and in which rows?"""
import sys, os, math, importlib.util, numpy as np
from multiprocessing import Pool
os.chdir(os.path.expanduser("~/d6")); os.environ["FOLD_KMAX"] = "300"
sys.argv = ["d6_cells.py", "combhmiV_all.npz", "1", "/dev/null"]
spec = importlib.util.spec_from_file_location("m", "d6_cells.py"); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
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
# (2) the band in uniform time: DFT power at f0 vs +-60 resolution elements, per cell, per row
i5 = [i for i in range(m.NLAT) if abs(m.lat_of(i) + 5) < 1e-6][0]; f0 = 33 * m.rate_local(i5); T = m.t[-1] - m.t[0]
def row_power(i, f):
    rat = []
    for j in range(m.NLON):
        pr = m.prep(i, j)
        if pr is None: continue
        g, y = pr; tt = m.t[g]; y = y - y.mean(); d = np.floor(tt - tt.min()).astype(int); nd = d.max() + 1
        z = y * np.exp(-2j * np.pi * f * (tt - tt.min())); zb = np.bincount(d, z.real, nd) + 1j * np.bincount(d, z.imag, nd)
        tb = np.arange(nd) + 0.5; js = np.arange(-60, 61)
        P = np.array([abs(np.sum(zb * np.exp(-2j * np.pi * (jj / T) * tb)))**2 for jj in js]); rat.append(P[60] / P[np.abs(js) >= 5].mean())
    return float(np.median(rat)) if rat else float("nan"), len(rat)
print(f"(2) band frequency f0 = 33 x local rate(-5 deg) = {f0:.5f} c/d ({24/f0:.3f} h); uniform-time power ratio (median over the row's cells):")
with Pool(12) as p: rows = p.starmap(row_power, [(i, f0) for i in range(m.NLAT)])
for i, (r_, n_) in enumerate(rows): print(f"  lat {m.lat_of(i):+5.1f}: ratio {r_:8.1f} ({n_} cells)")
print("  same at f0 +- 0.01 c/d (control):", [round(row_power(i5, f0 + d_)[0], 1) for d_ in (-0.01, 0.01)])
