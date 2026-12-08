# Roman WFI bulge time series: aperture photometry of isolated stars on calibrated level-2 images.
# Usage: phot.py <detector, e.g. 01>   -> ~/roman/phot_wfi<det>.npz
import sys, os, glob, numpy as np, warnings
import roman_datamodels as rdm
from scipy import ndimage
from scipy.spatial import cKDTree
from photutils.aperture import CircularAperture, CircularAnnulus, aperture_photometry, ApertureStats
from astropy.stats import SigmaClip
warnings.filterwarnings("ignore")
DET = sys.argv[1]; H = os.path.expanduser("~/roman/")
tm = {l.split()[0]: float(l.split()[1]) for l in open(H + "field_files.txt")}
SEL = sys.argv[2] if len(sys.argv) > 2 else "_"            # second exposure of each visit: the first is trailed (no guiding while settling)
files = sorted([f for f in glob.glob(H + "cal/*_wfi%s_f146_cal.asdf" % DET) if SEL in f], key=lambda f: tm[os.path.basename(f)])
RAD = (2.0, 3.0, 4.0); ANN = (8.0, 14.0); EDGE = 20


def load(f):
    m = rdm.open(f); d = np.array(m.data, dtype=np.float32); dq = np.array(m.dq); e = np.array(m.err, dtype=np.float32)
    bad = ~np.isfinite(d) | ((dq & 1) != 0) | ~np.isfinite(e); sat = (dq & 2) != 0
    meta = dict(conv=float(m.meta.photometry.conversion_megajanskys), pixarea=float(m.meta.photometry.pixel_area), exptime=float(m.meta.exposure.effective_exposure_time),
                start=str(m.meta.exposure.start_time), flux_step=str(m.meta.cal_step.flux))
    return d, e, bad, sat, m.meta.wcs, meta


def measure(d, e, bad, sat, x, y):
    d0 = np.where(bad, 0.0, d); pos = np.c_[x, y]; out = {}
    ann = CircularAnnulus(pos, *ANN); st = ApertureStats(d, ann, mask=bad, sigma_clip=SigmaClip(3.0, maxiters=5)); bkg = np.asarray(st.median); out["bkg"] = bkg; out["bstd"] = np.asarray(st.std)
    for r in RAD:
        ap = CircularAperture(pos, r)
        s = np.asarray(aperture_photometry(d0, ap, method="exact")["aperture_sum"]); v = np.asarray(aperture_photometry(np.where(bad, 0.0, e.astype(np.float64) ** 2), ap, method="exact")["aperture_sum"])
        nb = np.asarray(aperture_photometry(bad.astype(float), ap, method="center")["aperture_sum"]); ns = np.asarray(aperture_photometry(sat.astype(float), ap, method="center")["aperture_sum"])
        out["f%d" % r] = np.where(nb > 0, np.nan, s - bkg * ap.area); out["e%d" % r] = np.sqrt(v); out["ns%d" % r] = ns
    return out


def centroid(d, bad, x, y, bkg, half=2, it=3):
    x = x.copy(); y = y.copy(); ny, nx = d.shape; g = np.arange(-half, half + 1)
    for _ in range(it):
        xi = np.clip(np.rint(x).astype(int), half, nx - half - 1); yi = np.clip(np.rint(y).astype(int), half, ny - half - 1)
        cut = d[yi[:, None, None] + g[None, :, None], xi[:, None, None] + g[None, None, :]] - bkg[:, None, None]
        cut = np.where(np.isfinite(cut), cut, 0.0); cut = np.clip(cut, 0, None); s = cut.sum((1, 2)); s[s <= 0] = np.nan
        x = xi + (cut * g[None, None, :]).sum((1, 2)) / s; y = yi + (cut * g[None, :, None]).sum((1, 2)) / s
    return x, y


# ---------- reference exposure: detection and isolation ----------
r2 = [f for f in files if "_0002_" in f]; ref = r2[len(r2) // 2]; d, e, bad, sat, w, meta = load(ref); print("detector", DET, "files", len(files), "reference", os.path.basename(ref), meta, flush=True)
sky = ndimage.median_filter(d[::8, ::8], size=9); sky = ndimage.zoom(sky, 8, order=1)[:d.shape[0], :d.shape[1]]
dd = np.where(bad, -1e9, d - sky); mx = ndimage.maximum_filter(dd, size=5)
noise = 1.4826 * np.nanmedian(np.abs(d[~bad] - np.nanmedian(d[~bad])))
py, px = np.where((dd == mx) & (dd > 3 * noise)); keep = (px > EDGE) & (px < d.shape[1] - EDGE) & (py > EDGE) & (py < d.shape[0] - EDGE); px = px[keep].astype(float); py = py[keep].astype(float)
print("sky median %.2f DN/s | robust pixel scatter %.2f | peaks %d" % (np.nanmedian(sky), noise, len(px)), flush=True)
m0 = measure(d, e, bad, sat, px, py); f3 = m0["f3"]
tree = cKDTree(np.c_[px, py]); nb = tree.query_ball_point(np.c_[px, py], 9.0)
fz = np.nan_to_num(f3, nan=1e9); contam = np.array([(fz[j].sum() - fz[i]) for i, j in enumerate(nb)])
ok = np.isfinite(f3) & (f3 > 50) & (contam < 0.03 * f3) & (m0["ns3"] == 0)
xs, ys = centroid(d, bad, px[ok], py[ok], m0["bkg"][ok]); ra, dec = w(xs, ys)
print("isolated unsaturated stars (neighbour flux within 9 px < 3%%): %d of %d measurable peaks" % (ok.sum(), np.isfinite(f3).sum()), flush=True)
N = len(ra); E = len(files); keys = ["bkg", "bstd"] + ["%s%d" % (a, r) for r in RAD for a in ("f", "e", "ns")]
A = {k: np.full((N, E), np.nan, np.float32) for k in keys}; X = np.full((N, E), np.nan, np.float32); Y = X.copy(); T = np.zeros(E); names = []; metas = []; SX = np.full(E, np.nan); SY = SX.copy(); DXY = np.full((E, 2), np.nan)
for j, f in enumerate(files):
    d, e, bad, sat, w, meta = load(f); T[j] = tm[os.path.basename(f)]; names.append(os.path.basename(f)); metas.append(meta)
    x0, y0 = w.invert(ra, dec); inside = np.isfinite(x0) & (x0 > EDGE) & (x0 < d.shape[1] - EDGE) & (y0 > EDGE) & (y0 < d.shape[0] - EDGE); ii = np.where(inside)[0]
    if not len(ii):
        continue
    b0 = measure(d, e, bad, sat, x0[ii], y0[ii])["bkg"]; x1, y1 = centroid(d, bad, x0[ii], y0[ii], np.nan_to_num(b0))
    good = np.isfinite(x1) & (np.hypot(x1 - x0[ii], y1 - y0[ii]) < 1.5); ii = ii[good]; x1 = x1[good]; y1 = y1[good]
    r = measure(d, e, bad, sat, x1, y1)
    for k in keys:
        A[k][ii, j] = r[k]
    X[ii, j] = x1; Y[ii, j] = y1
    bs = np.where(np.isfinite(r["f3"]) & (r["f3"] > 3000))[0][:3000]; g = np.arange(-4, 5)
    xi = np.rint(x1[bs]).astype(int); yi = np.rint(y1[bs]).astype(int)
    cut = np.clip(np.nan_to_num(d[yi[:, None, None] + g[None, :, None], xi[:, None, None] + g[None, None, :]] - r["bkg"][bs][:, None, None]), 0, None); sm = cut.sum((1, 2))
    cx = (cut * g[None, None, :]).sum((1, 2)) / sm; cy = (cut * g[None, :, None]).sum((1, 2)) / sm
    SX[j] = np.nanmedian(np.sqrt((cut * (g[None, None, :] - cx[:, None, None]) ** 2).sum((1, 2)) / sm)); SY[j] = np.nanmedian(np.sqrt((cut * (g[None, :, None] - cy[:, None, None]) ** 2).sum((1, 2)) / sm))
    DXY[j] = (np.median(x1 - x0[ii]), np.median(y1 - y0[ii]))
    print("%2d %s on detector %d | measured %d | median centring offset from WCS %.3f px" % (j, names[-1][:28], len(ii), np.isfinite(r["f3"]).sum(), np.median(np.hypot(x1 - x0[ii], y1 - y0[ii]))), "| star width x %.2f y %.2f px" % (SX[j], SY[j]), flush=True)
np.savez(H + "phot_wfi%s.npz" % DET, ra=ra, dec=dec, x=X, y=Y, t=T, names=np.array(names), conv=np.array([m["conv"] for m in metas]), pixarea=np.array([m["pixarea"] for m in metas]),
         exptime=np.array([m["exptime"] for m in metas]), sx=SX, sy=SY, dxy=DXY, **A)
print("PHOT DONE", DET, N, E)
