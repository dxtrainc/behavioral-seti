"""Write PREP/Yu.npy = Y[:, used] contiguous float16 (the engine's preferred layout). Usage: d7_mk_yu.py PREP"""
import sys, numpy as np
P = sys.argv[1]; Y = np.load(f"{P}/Y.npy", mmap_mode="r"); used = np.load(f"{P}/used.npy"); ui = np.flatnonzero(used)
Yu = np.lib.format.open_memmap(f"{P}/Yu.npy", mode="w+", dtype=np.float16, shape=(Y.shape[0], len(ui)))
for r in range(0, Y.shape[0], 65536): Yu[r:r + 65536] = Y[r:r + 65536][:, ui]
Yu.flush(); print("Yu", Yu.shape)
