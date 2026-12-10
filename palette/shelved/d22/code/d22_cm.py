#!/usr/bin/env python3
"""D22 common mode. For every transit: the median x of reference transits = transits of other sample stars within R degrees
on the sky and within tau days, apparent G within 1 mag, and MORE than 300 ly from the star in space. All combinations of
R (1.5, 3, 6, 10 deg) and tau (0.05, 0.1, 0.5, 2 d) in one pass. Output cm_K.npz: med[combo, transit], cnt[combo, transit]
in the (star, time) order of d22_lib.epochs().
Usage: d22_cm.py <nproc> [far_ly, default 300] [output name, default cm_K.npz]. far_ly = 0: no exclusion by distance
(every star is treated alike, whether or not its references include its neighbours in space)."""
import os, sys, time, numpy as np
from multiprocessing import Pool
import d22_lib as B
RS = (1.5, 3.0, 6.0, 10.0); TAUS = (0.05, 0.1, 0.5, 2.0); COMBOS = [(r, ta) for r in RS for ta in TAUS]; DG = 1.0; FAR = float(sys.argv[2]) if len(sys.argv) > 2 else 300.0; OUTNAME = sys.argv[3] if len(sys.argv) > 3 else "cm_K.npz"
if __name__ == "__main__":
    NP = int(sys.argv[1]); t0 = time.time()
    Z = B.geom(); E = B.epochs(); XYZ = Z["xyz"].astype("f8"); UU = XYZ / np.linalg.norm(XYZ, axis=1)[:, None]
    o = np.argsort(E["t"], kind="stable"); T = E["t"][o]; ST = E["star"][o]; X = E["x"][o]
    UT = UU[ST]; PT = XYZ[ST]; GT = Z["g"][ST]; N = len(T); COSR = np.cos(np.radians(RS)); TMAX = max(TAUS); CMAX = COSR.min()
    LO = np.searchsorted(T, T - TMAX, side="left"); HI = np.searchsorted(T, T + TMAX, side="right")

    def work(ch):
        a0, a1 = ch; med = np.full((len(COMBOS), a1 - a0), np.nan, np.float32); cnt = np.zeros((len(COMBOS), a1 - a0), np.int16)
        for a in range(a0, a1):
            if not np.isfinite(X[a]):
                continue
            l, h = LO[a], HI[a]; cs = UT[l:h] @ UT[a]; m = np.nonzero(cs > CMAX)[0]
            if not len(m):
                continue
            j = l + m; cs = cs[m]; xv = X[j]
            k = np.isfinite(xv) & (ST[j] != ST[a]) & (np.abs(GT[j] - GT[a]) <= DG) & (((PT[j] - PT[a]) ** 2).sum(axis=1) >= FAR * FAR)
            if not k.any():
                continue
            cs, xv, dt = cs[k], xv[k], np.abs(T[j[k]] - T[a])
            for ci, (r, ta) in enumerate(COMBOS):
                s = (cs >= COSR[RS.index(r)]) & (dt <= ta); n = int(s.sum())
                if n:
                    cnt[ci, a - a0] = min(n, 32000); med[ci, a - a0] = np.median(xv[s])
        return a0, med, cnt

    edges = np.linspace(0, N, 801).astype(np.int64); chunks = [(int(edges[i]), int(edges[i + 1])) for i in range(800)]
    MED = np.full((len(COMBOS), N), np.nan, np.float32); CNT = np.zeros((len(COMBOS), N), np.int16)
    with Pool(NP) as p:
        for n, (a0, med, cnt) in enumerate(p.imap_unordered(work, chunks)):
            MED[:, a0:a0 + med.shape[1]] = med; CNT[:, a0:a0 + med.shape[1]] = cnt
            if n % 100 == 0:
                print("chunk", n + 1, "of 800 | %.0f s" % (time.time() - t0), flush=True)
    inv = np.empty(N, np.int64); inv[o] = np.arange(N)     # back to (star, time) order
    np.savez(os.path.join(B.DIR, OUTNAME), med=MED[:, inv], cnt=CNT[:, inv], combos=np.array(COMBOS))
    for ci, (r, ta) in enumerate(COMBOS):
        c = CNT[ci][np.isfinite(X)]
        print("R %4.1f deg, tau %.2f d: references per transit 5/50/95 pct %s | transits with >= 10: %.1f%% | >= 20: %.1f%%" % (r, ta, np.percentile(c, [5, 50, 95]).astype(int).tolist(), 100 * np.mean(c >= 10), 100 * np.mean(c >= 20)), flush=True)
    print("CM DONE %.0f s" % (time.time() - t0))
