#!/usr/bin/env python3
"""Build ~/eovsa/d1/kf_fold_pmdump.py = kf_fold_gpu_inj.py + a dump of the raw p-mode Fourier powers (bit frequency and every
decoy) per (pol, scale, bit) to OUT.pmdump.npz. POST-HOC diagnostic only; statistics unchanged."""
import os
s = open(os.path.expanduser("~/eovsa/kf/kf_fold_gpu_inj.py")).read()
def rep(a, b):
    global s; assert s.count(a) == 1, a; s = s.replace(a, b)
rep("        Pw = xp.abs(Sc @ E)**2\n", "        Pw = xp.abs(Sc @ E)**2; DUMP[f'{CUR[0]}|{CUR[1]}|{k}'] = np.asarray(Pw if CPU else xp.asnumpy(Pw)); DUMP[f'fr|{CUR[0]}|{CUR[1]}|{k}'] = np.array([f0] + list(fd))\n")
rep("res = {}\n", "res = {}; DUMP = {}; CUR = [0, 0]\n")
rep("            cyc = psi[vv] * sc;", "            CUR[0], CUR[1] = p, si; cyc = psi[vv] * sc;")
rep('print(f"DONE {time.time()-t0:.0f} s -> {OUT}", flush=True)', 'np.savez(OUT + ".pmdump.npz", **DUMP); print(f"DONE {time.time()-t0:.0f} s -> {OUT} (+ pmdump)", flush=True)')
s = s.replace('"""[INJECTION copy', '"""[POST-HOC p-mode power dump copy] [INJECTION copy', 1)
open(os.path.expanduser("~/eovsa/d1/kf_fold_pmdump.py"), "w").write(s); print("built kf_fold_pmdump.py")
