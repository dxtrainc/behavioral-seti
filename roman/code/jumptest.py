# What triggers the jump flags on star pixels in the archive level-2 images? Three checks per exposure:
#  (1) pointing jitter recorded in the header vs the fraction of flagged star-core pixels
#  (2) at which read group ("resultant") the jumps are flagged: same for all stars of an exposure, different between exposures?
#  (3) the star centroid measured inside the exposure from the raw ramp (differences of successive resultants)
# and (4) flagged fraction of peak pixels vs flank pixels at equal brightness.
# Usage: jumptest.py <detector> ; output printed, arrays saved to jumptest_wfi<det>.npz
import sys, os, numpy as np, warnings, roman_datamodels as rdm; warnings.filterwarnings("ignore")
DET = sys.argv[1]; H = os.path.expanduser("~/roman/"); Z = np.load(H + "phot_wfi%s.npz" % DET); names = [str(s) for s in Z["names"]]
idx = [j for j in range(len(names)) if os.path.exists(H + "uncal/" + names[j].replace("_cal", "_uncal"))]
f3 = Z["f3"].astype(float); med = np.nanmedian(f3[:, idx], 1); nsat = np.nansum(Z["ns4"][:, idx], 1)
star = np.where(np.isfinite(med) & (nsat == 0) & (med > 400) & (med < 3500))[0]; print("detector", DET, "exposures", len(idx), "stars used (aperture flux 400-3500 DN/s, never saturated)", len(star))
g = np.arange(-4, 5); MID = np.array([1.0, 2.5, 6.5, 18.5, 21.0]) * 3.16247; rows = []; PK = []; FL = []
print("exposure            guide  jitter major/minor (header)  PA    | flagged core px | jump read-group shares (1..4)     | centroid inside exposure, px relative to whole-ramp centroid: (dx, dy) in intervals 1-4   | track rms px")
for j in idx:
    A = rdm.open(H + "cal/" + names[j]); gs = dict(A.meta.guide_star); dq = np.array(A.dq); ji = np.array(A.jump_indices); d = np.array(A.data, dtype=np.float32)
    cols = [int(ji[:, c].max()) for c in range(3)]; rc = int(np.argmin(cols)); yc_, xc_ = [c for c in range(3) if c != rc]
    jm = np.zeros((5,) + dq.shape, bool); jm[np.clip(ji[:, rc], 0, 4), ji[:, yc_], ji[:, xc_]] = True
    x = Z["x"][star, j]; y = Z["y"][star, j]; ok = np.isfinite(x) & (x > 12) & (x < 4076) & (y > 12) & (y < 4076); xi = np.rint(x[ok]).astype(int); yi = np.rint(y[ok]).astype(int)
    core = (yi[:, None, None] + g[None, 3:6, None], xi[:, None, None] + g[None, None, 3:6]); flag = ((dq[core] & 4) != 0)
    share = np.array([jm[k][core].sum() for k in range(5)], float); share = share / max(share.sum(), 1)
    # (4) peak vs flank pixels at equal brightness: the central pixel of stars centred within 0.15 px, vs the brighter direct neighbour of stars centred near a pixel edge
    cx = x[ok] - xi; cy = y[ok] - yi; cen = np.hypot(cx, cy) < 0.15; c3 = d[core]; pk = c3[:, 1, 1]
    PK.append(np.c_[pk[cen], flag[cen, 1, 1]]); edge = (np.abs(cx) > 0.3) & (np.abs(cy) < 0.15); sx = np.where(cx[edge] > 0, 2, 0); FL.append(np.c_[c3[edge, 1, 1], flag[edge, 1, 1]]); FL.append(np.c_[c3[edge, 1, sx], flag[edge, 1, sx]])
    # (3) raw ramp: centroid of each resultant difference
    U = rdm.open(H + "uncal/" + names[j].replace("_cal", "_uncal")); r = np.array(U.data, dtype=np.float32)[:, 4:-4, 4:-4]
    cut = r[:, yi[:, None, None] + g[None, :, None], xi[:, None, None] + g[None, None, :]]                       # (5, n, 9, 9)
    good = cut[4].max((1, 2)) < 45000
    def cent(im):
        ring = np.concatenate([im[:, 0, :], im[:, -1, :], im[:, 1:-1, 0], im[:, 1:-1, -1]], 1); im = im - np.median(ring, 1)[:, None, None]; c = np.clip(im[:, 2:7, 2:7], 0, None); s = c.sum((1, 2)); s[s <= 0] = np.nan
        return (c * g[None, None, 2:7]).sum((1, 2)) / s, (c * g[None, 2:7, None]).sum((1, 2)) / s
    x0, y0 = cent(cut[4] - cut[0]); tr = []
    for k in range(4):
        xk, yk = cent(cut[k + 1] - cut[k]); tr.append((np.nanmedian((xk - x0)[good]), np.nanmedian((yk - y0)[good])))
    tr = np.array(tr); wts = np.diff(MID); rms = np.sqrt((wts[:, None] * tr ** 2).sum() / wts.sum())
    jmaj = float(gs.get("jitter_major", np.nan)); jmin = float(gs.get("jitter_minor", np.nan)); pa = float(gs.get("jitter_position_angle", np.nan))
    rows.append((jmaj, jmin, pa, flag.mean(), rms) + tuple(share[1:]) + tuple(tr.ravel()))
    print("%s  %-5s  %7.2f / %6.2f          %6.1f | %7.3f         | %s | %s | %.3f" % (names[j][13:25], gs.get("guide_mode"), jmaj, jmin, pa, flag.mean(), " ".join("%.2f" % s for s in share[1:]), " ".join("(%+.3f,%+.3f)" % tuple(t) for t in tr), rms), flush=True)
R = np.array(rows); np.savez(H + "jumptest_wfi%s.npz" % DET, rows=R, names=np.array([names[j] for j in idx]))
def rk(a): return np.argsort(np.argsort(a)).astype(float)
def sp(a, b): return np.corrcoef(rk(a), rk(b))[0, 1]
print("\nSUMMARY detector", DET)
print("  rank correlation across exposures: header jitter (major) vs flagged core fraction %.2f | measured centroid track rms vs flagged fraction %.2f | header jitter vs measured track %.2f" % (sp(R[:, 0], R[:, 3]), sp(R[:, 4], R[:, 3]), sp(R[:, 0], R[:, 4])))
print("  flagged core fraction: min %.3f median %.3f max %.3f | header jitter major: min %.1f median %.1f max %.1f | track rms px: min %.3f median %.3f max %.3f" % (R[:, 3].min(), np.median(R[:, 3]), R[:, 3].max(), R[:, 0].min(), np.median(R[:, 0]), R[:, 0].max(), R[:, 4].min(), np.median(R[:, 4]), R[:, 4].max()))
print("  share of jumps by read group, mean over exposures: %s | exposure-to-exposure range of the largest share: %.2f to %.2f" % (np.round(R[:, 5:9].mean(0), 2), R[:, 5:9].max(1).min(), R[:, 5:9].max(1).max()))
PK = np.concatenate(PK); FL = np.concatenate(FL); print("  (4) flagged fraction at equal pixel brightness (DN/s):   peak pixel of a centred star   |   pixel of a star sitting on a pixel edge (steep side of the image)")
for lo, hi in ((50, 100), (100, 200), (200, 400), (400, 800), (800, 1600)):
    a = PK[(PK[:, 0] >= lo) & (PK[:, 0] < hi)]; b = FL[(FL[:, 0] >= lo) & (FL[:, 0] < hi)]
    print("      %4d-%-4d   %.3f (n %d)   |   %.3f (n %d)" % (lo, hi, a[:, 1].mean() if len(a) else np.nan, len(a), b[:, 1].mean() if len(b) else np.nan, len(b)))
