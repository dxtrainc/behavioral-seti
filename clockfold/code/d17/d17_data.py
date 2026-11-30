"""d17_data.py -- D17 Part B input cache: VIRGO TSI (3rd column, ppm of its median) and SPM blue/green/red (ppm) on one
common 1-min grid (TAI minutes from 1996-01-23T00:00:00), NaN where missing. Also the UT-day index of each minute
and the time in days since 2010-01-01 (for the clocks). Output ~/d17/virgo_1min.npz."""
import numpy as np, os
from astropy.io import fits
os.chdir(os.path.expanduser("~/virgo"))
E = np.datetime64("1996-01-23T00:00:00")
def dmin(dt64): return (dt64 - E).astype("timedelta64[s]").astype(float) / 60.0
tsi = fits.open("VIRGO_TSI_Minute.fits")[0].data
t_tsi = dmin(np.datetime64("1958-01-01T00:00:00")) + tsi[:, 0] / 60.0
spm = {c: fits.open(f"VIRGO-SPM-{c}-L2-MISSIONLONG.fits")[0].data for c in ("BLUE", "GREEN", "RED")}
t_spm = dmin(np.datetime64("1996-01-23T00:00:04.460")) + spm["GREEN"][:, 0] / 60.0
N = int(max(t_tsi.max(), t_spm.max())) + 2
out = {}
def put(tm, v):
    a = np.full(N, np.nan, np.float32); i = np.round(tm).astype(np.int64); ok = np.isfinite(v) & (i >= 0) & (i < N); a[i[ok]] = v[ok]; return a
x = tsi[:, 2]; out["TSI"] = put(t_tsi, (x / np.nanmedian(x) - 1.0) * 1e6)
for c in spm: out[c] = put(t_spm, spm[c][:, 1])
tmin = np.arange(N, dtype=np.float64)
t2010 = (tmin * 60.0 + (E - np.datetime64("2010-01-01T00:00:00")).astype("timedelta64[s]").astype(float)) / 86400.0
np.savez(os.path.expanduser("~/d17/virgo_1min.npz"), t2010=t2010, **out)
for k, v in out.items(): print(k, f"{np.isfinite(v).mean():.3f} finite, first {np.argmax(np.isfinite(v))/1440:.1f} d, rms {np.nanstd(v):.0f} ppm")
print("minutes", N, "days", N / 1440)
