# JWST NIRCam grism time series -> band light curves per visit. Usage: bands.py  (reads ~/jwst/x1d, writes ~/jwst/lc_<visit>.npz)
import os, glob, re, numpy as np, collections
from astropy.io import fits
H = os.path.expanduser("~/jwst/"); vis = collections.defaultdict(list)
for f in sorted(glob.glob(H + "x1d/*_x1dints.fits")): vis[re.match(r"(jw\d+_\d+_\d+)", os.path.basename(f)).group(1)].append(f)
for v, fl in vis.items():
    T = []; S = []; W = None; meta = None
    for f in sorted(fl, key=lambda s: int(re.search(r"seg(\d+)", s).group(1))):
        with fits.open(f, memmap=False) as h:
            p = h[0].header; e = h["EXTRACT1D"].data; it = h["INT_TIMES"].data
            if meta is None: meta = {k: p.get(k) for k in ("TARGNAME", "FILTER", "PUPIL", "SUBARRAY", "NINTS", "NGROUPS", "EFFINTTM", "DATE-OBS", "TIME-OBS", "CAL_VER")}; W = np.array(e["WAVELENGTH"][0], float)
            fx = np.array(e["FLUX"], np.float32); n = min(len(fx), len(it)); S.append(fx[:n]); T.append(np.array(it["int_mid_BJD_TDB"][:n], float))
    S = np.concatenate(S); T = np.concatenate(T); o = np.argsort(T); S = S[o]; T = T[o]
    np.savez(H + "lc_%s.npz" % v, t=T, wave=W, spec_med=np.nanmedian(S[::50], 0), flux=S, meta=str(meta)); print(v, meta, "integrations", len(T), "span h %.2f" % ((T[-1] - T[0]) * 24), "wave %.2f-%.2f" % (np.nanmin(W), np.nanmax(W)), flush=True)
