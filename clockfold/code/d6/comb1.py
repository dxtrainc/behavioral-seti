"""HMI comb diagnostic 1 (post-hoc, unregistered): sampling, disc spectrum, Carrington cells vs DETECTOR-FRAME bins."""
import numpy as np
Z = np.load("/home/dxtra/d6/combhmiV_all.npz", allow_pickle=True)
t, tobs, crln, disc, cell, mu = Z["t"], Z["tobs"], Z["crln"], Z["disc"], Z["cell"].astype(np.float64), Z["mu"]
clat, clon = Z["clat"], Z["clon"]
print("t0", Z["t0"], "t range", t[0], t[-1], "n", len(t)); print("t vs tobs (s):", np.percentile((t - tobs) * 86400, [0, 50, 100]))
frac = (t * 24) % 1; print("t*24 mod 1 percentiles:", np.round(np.percentile(frac, [0, 1, 50, 99, 100]), 5))
h = np.round(t * 24).astype(int); h -= h.min(); N = h.max() + 1; f = np.fft.rfftfreq(N, 1 / 24.0)
def spec(y):
    ok = np.isfinite(y); x = np.zeros(N); x[h[ok]] = y[ok] - y[ok].mean(); return np.abs(np.fft.rfft(x)) ** 2
def report(name, P, lines=(1.2567, 1.2200, 1.1833, 1.9267, 11.98, 1.0027, 2.0055)):
    med = np.median(P[(f > 0.5) & (f < 12)])
    for L in lines:
        w = np.abs(f - L) < 0.003; k = np.flatnonzero(w)[np.argmax(P[w])]; print(f"  {name}: near {L:.4f}: peak f {f[k]:.5f} power/median {P[k]/med:9.1f}")
print("DISC"); report("disc", spec(disc))
# Carrington cells: sum of spectra over valid cells in rows -45..+25
rows = [i for i, la in enumerate(clat) if -45 <= la <= 25]
Pc = np.zeros(len(f)); n = 0
for i in rows:
    for j in range(len(clon)):
        y = np.where(mu[:, i, j] > 0.3, cell[:, i, j], np.nan)
        if np.isfinite(y).sum() > 20000: Pc += spec(y); n += 1
print("CARRINGTON cells summed:", n); report("carr", Pc)
# detector-frame bins: cell value re-binned by central-meridian distance (10 deg), per row; remove each bin's time mean
cmd = ((clon[None, :] - crln[:, None] + 180) % 360) - 180               # (T, 36) CMD of each cell centre
Pd = np.zeros(len(f)); nd = 0; amp = {}
for i in rows:
    for b in range(-6, 6):
        sel = (cmd >= 10 * b) & (cmd < 10 * b + 10) & (mu[:, i, :] > 0.3)
        v = np.where(sel, cell[:, i, :], np.nan); cnt = sel.sum(1)
        y = np.where(cnt > 0, np.nansum(v, 1) / np.maximum(cnt, 1), np.nan)
        if np.isfinite(y).sum() > 20000:
            P = spec(y); Pd += P; nd += 1
            w = np.abs(f - 1.2567) < 0.003; k = np.flatnonzero(w)[np.argmax(P[w])]; ok = np.isfinite(y).sum()
            amp[(int(clat[i]), 10 * b + 5)] = 2 * np.sqrt(P[k]) / ok      # sinusoid amplitude (m/s) at the line
print("DETECTOR-FRAME bins summed:", nd); report("det", Pd)
np.save("/home/dxtra/d6/comb_detamp.npy", np.array([(a, b, v) for (a, b), v in amp.items()]))
print("amplitude (m/s) of the ~1.2567 line by detector position (rows lat, cols CMD centre):")
cm = sorted({b for _, b in amp}); print("      " + " ".join(f"{c:6d}" for c in cm))
for la in sorted({a for a, _ in amp}): print(f"{la:+5d} " + " ".join(f"{amp.get((la, c), np.nan):6.2f}" for c in cm))
# top lines in the detector-frame sum
med = np.median(Pd[(f > 0.5) & (f < 12)]); idx = np.argsort(Pd * ((f > 0.3) & (f < 12)))[::-1]; seen = []
for k in idx:
    if all(abs(f[k] - s) > 0.01 for s in seen): seen.append(f[k]); print(f"  det top: {f[k]:.5f} c/d  ({24/f[k]:.3f} h)  {Pd[k]/med:8.1f}")
    if len(seen) >= 20: break
