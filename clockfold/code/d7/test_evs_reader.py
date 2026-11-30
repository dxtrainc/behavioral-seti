"""Round-trip test of d7_evs on a SYNTHETIC file in the documented layout (no real EVE file is opened)."""
import numpy as np, os, d7_evs
lam = 3.01 + 0.02 * np.arange(5200); n = 90; r = np.random.default_rng(1)
irr = (1e-4 * (1 + 0.01 * r.standard_normal((n, 5200)))).astype(np.float32); irr[:, :100] = -1.0; irr[5, 2000:2010] = -1.0
flags = np.zeros(n, np.uint8); flags[10] = 2; sc = np.zeros(n, np.uint8); sc[20] = 3
p = "synth/EVS_L2B_2099001_008_01.fit.gz"; os.makedirs("synth", exist_ok=True)
d7_evs.write_synthetic(p, lam, 1.9e9 + 60.0 * np.arange(n), np.full(n, 2099001), 30.0 + 60 * np.arange(n), irr, flags=flags, sc_flags=sc)
d = d7_evs.read_evs(p)
assert d["irr"].shape == (n, 5200) and np.allclose(d["lam"], lam, atol=1e-4) and np.array_equal(d["irr"], irr)
assert not d["good"][:, :100].any() and not d["good"][5, 2000:2010].any() and d["good"][6, 2000:2010].all()
assert d["megs_b_missing"][10] and not d["megs_b_missing"][11] and not d["sc_clear"][20] and d["sc_clear"][21]
print("reader round-trip OK:", d["irr"].shape, "good fraction %.4f" % d["good"].mean(), "file", os.path.getsize(p), "bytes")
