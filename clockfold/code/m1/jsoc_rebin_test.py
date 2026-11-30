"""JSOC server-side rebin test (2026-10-25): export one day of hmi.V_45s binned 4096->1024 (rebin, boxcar, scale 0.25),
reduce with dop_pilot.reduce_one minus its own 4x4 step, compare with the stored full-resolution reduction, time it."""
import sys, os, time, glob, inspect, numpy as np
sys.path.insert(0, os.path.expanduser("~/sdo")); import dop_pilot as dp, drms
DAY, REF = "2014.06.15", os.path.expanduser("~/sdo/dop2014/red/20140615.npz")
OUT = os.path.expanduser("~/m1/jsoc_test"); os.makedirs(OUT, exist_ok=True)
src = inspect.getsource(dp.reduce_one)
old = """        n = D.shape[0] // 4
        B = np.nanmean(D[:n * 4, :n * 4].reshape(n, 4, n, 4), axis=(1, 3))          # 1024^2
        cx, cy = (hd["CRPIX1"] - 0.5) / 4 - 0.5, (hd["CRPIX2"] - 0.5) / 4 - 0.5          # 0-based, rebinned
        R = hd["RSUN_OBS"] / (hd["CDELT1"] * 4); B0 = hd["CRLT_OBS"] * DEG; L0 = hd["CRLN_OBS"]; vr = hd.get("OBS_VR", 0.0)"""
new = """        B = D; INFO.append((D.shape, hd["CRPIX1"], hd["CRPIX2"], hd["CDELT1"]))
        cx, cy = hd["CRPIX1"] - 1.0, hd["CRPIX2"] - 1.0                                  # already 1024^2 (server rebin)
        R = hd["RSUN_OBS"] / hd["CDELT1"]; B0 = hd["CRLT_OBS"] * DEG; L0 = hd["CRLN_OBS"]; vr = hd.get("OBS_VR", 0.0)"""
assert src.count(old) == 1; INFO = []
ns = dict(vars(dp)); ns["INFO"] = INFO; exec(src.replace(old, new).replace("def reduce_one", "def reduce_rb"), ns); reduce_rb = ns["reduce_rb"]
c = drms.Client(email="<email>")
REUSE = sorted(glob.glob(os.path.join(OUT, "*.fits")))
ds = f"hmi.V_45s[{DAY}_00:01:30_TAI/1d@1h]"
t0 = time.time()
if REUSE: fl = REUSE
else:
  r = c.export(ds, method="url", protocol="fits", process={"rebin": {"method": "boxcar", "scale": 0.25}})
  r.wait(sleep=10); t1 = time.time(); print(f"export {r.id} staged in {t1 - t0:.0f} s; {len(r.urls)} files", flush=True)
  r.download(OUT); t2 = time.time()
  fl = sorted(glob.glob(os.path.join(OUT, "*.fits"))); mb = sum(os.path.getsize(f) for f in fl) / 1e6
  print(f"downloaded {len(fl)} files, {mb:.1f} MB in {t2 - t1:.0f} s ({mb / max(t2 - t1, 1):.2f} MB/s); {mb / max(len(fl), 1):.2f} MB per frame", flush=True)
rr = [x for x in map(reduce_rb, fl) if x is not None]; print("header sample (shape, CRPIX1, CRPIX2, CDELT1):", INFO[:2], flush=True)
Z = np.load(REF); K = lambda t: dp.ttai(str(t)).replace(microsecond=0).isoformat(timespec="minutes"); idx = {K(t): i for i, t in enumerate(Z["t_rec"])}
print("t_rec formats: export", rr[0][0] if rr else None, "| reference", Z["t_rec"][0])
dc, dd, sc = [], [], []
for x in rr:
    i = idx.get(K(x[0]))
    if i is None: continue
    a, b = x[8], Z["cellV"][i]; ok = np.isfinite(a) & np.isfinite(b)
    dc.append(np.abs(a[ok] - b[ok])); sc.append(np.abs(b[ok])); dd.append(abs(x[7] - Z["disc"][i]))
dc = np.concatenate(dc); sc = np.concatenate(sc)
print(f"matched {len(dd)} of {len(rr)} frames (ref {len(Z['t_rec'])}); cell |diff| median {np.median(dc):.3e} m/s, 99th pct {np.percentile(dc, 99):.3e}, max {dc.max():.3e} "
      f"(cell |V| median {np.median(sc):.1f} m/s); disc |diff| max {max(dd):.3e} m/s", flush=True)
for f in fl: os.remove(f)
