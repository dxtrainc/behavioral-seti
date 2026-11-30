import os, sys, numpy as np, importlib.util, hashlib
os.environ.update(FOLD_KMAX="300", DRYRUN="1", D6_DRYSEED="201", OMP_NUM_THREADS="1")
D = sys.argv[1]; sys.argv = ["d6b_cells.py", f"{D}/combhmiV_d6b.npz", "1", "/dev/null"]; sys.path.insert(0, D)
sp = importlib.util.spec_from_file_location("m", f"{D}/d6b_cells.py"); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
out = []
for ij in [(3, 4), (5, 20), (7, 33)]:
    _, tr, w, mt = m.cell_job(ij); out.append(np.concatenate([tr.ravel(), mt]))
a = np.concatenate(out); np.save(f"{D}/repro_{os.uname().nodename}.npy", a); print(os.uname().nodename, hashlib.sha256(a.tobytes()).hexdigest()[:16], a.size)
