#!/usr/bin/env python3
"""D21 part B, step 1: the e maps of one study. Usage: d21b_maps.py <d18|d19|d20> <stratum 1|2> <out_dir> [n_null] [n_dry] [dry_start]
Writes <out_dir>/maps_<study>_<stratum>.npz: centre star index, xyz, e_null (phase 2, r = 0..n_null-1), e_dry (phase 3,
r = dry_start+1..dry_start+n_dry; the gate uses dry_start 0, the rehearsal before sealing 200),
e_real (from the sealed real.npz) and MAPS_<study>.txt with gate G1 (regenerated null maxima against the sealed maxt.json)
and a check that this code reproduces the sealed real z values from the star values."""
import os, sys, time, numpy as np
import d21b_lib as LB
name, ST, OUT = sys.argv[1], int(sys.argv[2]), os.path.expanduser(sys.argv[3]); NN = int(sys.argv[4]) if len(sys.argv) > 4 else 1000; ND = int(sys.argv[5]) if len(sys.argv) > 5 else 50
D0 = int(sys.argv[6]) if len(sys.argv) > 6 else 0
os.makedirs(OUT, exist_ok=True); L = []
def out(*a):
    L.append(" ".join(str(x) for x in a)); print(L[-1], flush=True)
S = LB.Study(name, ST); t0 = time.time()
out("D21 PART B MAPS", name, "| keys", ["%d_%s%d" % ((ST,) + k) for k in S.keys], "| thresholds", {("%d_%s%d" % ((ST,) + k)): round(S.zthr["%d_%s%d" % ((ST,) + k)], 3) for k in S.keys},
    "| stratum", ST, "| group centres", len(S.cols), "| per k", {k: len(S.rows[k]) for k in LB.KS})
en = np.empty((NN, len(S.cols)), np.float32); worst = 0.0; nbad = 0
for r in range(NN):
    zs = S.z_from(S.null_values(2, r)); en[r] = S.emap(zs); km = S.keymax(zs); ref = S.mx["per_stat"][r]; assert ref["r"] == r
    d = max(abs(km[k] - ref[k]) for k in km); worst = max(worst, d); nbad += d > 1e-4
    if r % 100 == 0:
        print("null", r + 1, "of", NN, "%.0f s" % (time.time() - t0), flush=True)
out("G1: null realisations %d | largest difference of a regenerated key maximum from the sealed maxt.json %.2e | realisations differing by more than 1e-4: %d -> %s" % (
    NN, worst, nbad, "PASS" if nbad == 0 else "FAIL"))
ed = np.empty((ND, len(S.cols)), np.float32)
for i in range(ND):
    ed[i] = S.emap(S.z_from(S.null_values(3, D0 + i + 1)))
er_sealed = S.real_map_sealed(); er = S.emap(S.z_from(S.real_values())); fin = np.isfinite(er_sealed) | np.isfinite(er)
dd = float(np.max(np.abs(np.where(fin, er - er_sealed, 0.0)))) if fin.any() else 0.0
out("real map recomputed from the star values against the sealed real.npz: largest difference %.2e -> %s" % (dd, "PASS" if dd < 1e-4 else "FAIL"))
out("null maps: centres with a finite e %d of %d | 99.9th percentile of e over all null maps %.3f | null maxima of e: median %.3f" % (
    int(np.isfinite(en[0]).sum()), len(S.cols), float(np.percentile(en[np.isfinite(en)], 99.9)), float(np.median(en.max(axis=1)))))
np.savez(os.path.join(OUT, "maps_%s_%d.npz" % (name, ST)), centre=S.centre, sid=S.D.Z["sid"][S.centre], xyz=S.xyz, e_null=en, e_dry=ed, e_real=er_sealed.astype(np.float32), dry_start=D0, g1_ok=(nbad == 0) and dd < 1e-4)
open(os.path.join(OUT, "MAPS_%s_%d.txt" % (name, ST)), "w").write("\n".join(L) + "\n")
