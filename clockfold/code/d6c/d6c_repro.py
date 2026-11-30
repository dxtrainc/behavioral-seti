#!/usr/bin/env python3
"""D6c C5 extended (D6c_PREREG COMPUTE): 3-cell dry check (seed 301) - every node must give bit-identical true-clock p and max-T minima."""
import os, sys, hashlib, socket, importlib.util, numpy as np
os.environ.update(FOLD_KMAX="300", DRYRUN="1", D6_DRYSEED="301", OMP_NUM_THREADS="1")
D = os.path.dirname(os.path.abspath(__file__)); sys.argv = ["d6c_cells.py", f"{D}/combhmiV_d6b.npz", "1", "/dev/null"]; sys.path.insert(0, D)
sp = importlib.util.spec_from_file_location("m", f"{D}/d6c_cells.py"); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
a = np.concatenate([np.concatenate([tr.ravel(), mt]) for _, tr, w, mt in (m.cell_job(ij) for ij in [(3, 4), (5, 20), (7, 33)])])
h = hashlib.sha256(a.tobytes()).hexdigest()[:16]; print(socket.gethostname(), "numpy", np.__version__, "hash", h, "n", a.size, flush=True)
