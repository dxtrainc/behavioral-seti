import numpy as np, glob
from astropy.io import fits
import reduce_norp as R
for f in sorted(glob.glob("norp/1995/*.gz"))[100:106]:
    h = fits.open(f); ph, d = h[0].header, h[1].data
    T = np.asarray(d["Time"][0], float); sec = np.floor(T).astype(np.int64); s0 = sec.min(); ns = int(sec.max()-s0)+1; idx = sec-s0
    out = []
    for fr in ("1GHz", "9GHz"):
        I = np.asarray(d["CalI_"+fr][0], float); g = (np.asarray(d["DVal_"+fr][0])==1)&(np.asarray(d["Cal_"+fr][0])==0)&(I>0)
        n = np.bincount(idx[g], minlength=ns); s = np.bincount(idx[g], weights=I[g], minlength=ns)
        x = np.log(np.where(n>=5, s/np.maximum(n,1), np.nan))
        nm = ns//60+1; xm = np.full(nm*60, np.nan); xm[:ns] = x; m1 = np.nanmedian(xm.reshape(nm,60),1); base = np.repeat(R.runmed(m1,11),60)[:ns]
        dx = np.diff(x); dx = dx[np.isfinite(dx)]; sig = 1.4826*np.median(np.abs(dx-np.median(dx)))/np.sqrt(2)
        dev = x-base; fin = np.isfinite(dev)
        pos = (dev > 6*sig) & fin; neg = (dev < -6*sig) & fin
        dm = np.nanmedian(np.pad(dev,(0,nm*60-ns),constant_values=np.nan).reshape(nm,60),1)
        out.append(f"{fr}: sig {sig:.1e} pos {pos.mean():.1%} neg {neg.mean():.1%} 1min-dev-rms {np.nanstd(dm)/sig:.1f}sig max {np.nanmax(dev):+.3f} min {np.nanmin(dev):+.3f}")
    print(f[-18:-8], " | ".join(out))
