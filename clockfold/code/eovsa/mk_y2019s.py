"""D1 Amendment 1: ~/eovsa/y2019s/{red,auto} = symlinks to the SOLAR scans of 2019 in EOVSA's standard (Q2) setup only:
red: band centres (2.98, 5.51, 9.49, 15.50) GHz, all finite; auto: 451 channels on the standard grid (sfreq[0] = 1.1054 GHz);
times inside 2019. (The setup changed on 2019-02-23 ~15:29 UT; one scan, IDB20190222193048, has a corrupt time.)"""
import glob, os, numpy as np
from multiprocessing import Pool
E = os.path.expanduser("~/eovsa"); JD0 = 2455197.5; STD = np.array([2.98, 5.51, 9.49, 15.50])
def red_ok(f):
    z = np.load(f)
    if str(z["source"]) != "Sun": return None
    fc = np.asarray(z["fc"], float).ravel(); t = z["t10"] - JD0
    return f if (len(fc) == 4 and np.all(np.isfinite(fc)) and np.allclose(fc, STD, atol=0.01) and len(t) and t.min() >= 3287 and t.max() < 3652.5) else None
def auto_ok(f):
    z = np.load(f)
    if str(z["source"]) != "Sun" or z["P"].shape[-1] != 451: return None
    t = z["t60"] - JD0 if np.nanmax(z["t60"]) > 2e6 else z["t60"]
    return f if abs(float(z["sfreq"][0]) - 1.1054) < 1e-3 else None
for kind, fn in (("red", red_ok), ("auto", auto_ok)):
    os.makedirs(f"{E}/y2019s/{kind}", exist_ok=True)
    with Pool(16) as p: keep = [f for f in p.map(fn, sorted(glob.glob(f"{E}/y2019/{kind}/IDB2019*.npz")), chunksize=50) if f]
    for f in keep:
        dst = f"{E}/y2019s/{kind}/{os.path.basename(f)}"
        if not os.path.exists(dst): os.symlink(os.path.realpath(f), dst)
    print(kind, len(keep), "solar standard-setup scans; first", os.path.basename(keep[0]), "last", os.path.basename(keep[-1]))
