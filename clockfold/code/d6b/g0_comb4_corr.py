"""HMI comb diagnostic 4 (post-hoc): does the detector-frame 1.000 c/d pattern W(CMD) alone PREDICT the comb? Per row: W(cmd) =
mean over cells of the demodulated (1.000 c/d) values in 2-deg CMD bins; synthetic cell series Re[2 W(cmd(t)) e^{2 pi i t}] at
each cell's real visible samples, same high-pass; compare synthetic vs measured amplitude at 1 + n f_syn (n = -10..10) and 2 + n f_syn."""
import numpy as np
Z = np.load("/home/dxtra/d6b/combhmiV_d6b.npz", allow_pickle=True)
t, crln, cell, mu, clat, clon = Z["t"], Z["crln"], Z["cell"].astype(np.float64), Z["mu"], Z["clat"], Z["clon"]
FS = 1 / 27.2753; cmd = ((clon[None, :] - crln[:, None] + 180) % 360) - 180; BE = np.arange(-90, 91, 2)
hp = lambda y: y - np.convolve(y, np.ones(25) / 25, "same")
for i, la in enumerate(clat):
    if la not in (-25, -5, 15): continue
    S = []
    for j in range(len(clon)):
        ok = (mu[:, i, j] > 0.3) & np.isfinite(cell[:, i, j])
        if ok.sum() >= 20000: S.append((j, ok, hp(cell[ok, i, j])))
    W = {}
    for F0 in (1.0, 2.0):
        num = np.zeros(len(BE) - 1, complex); den = np.zeros(len(BE) - 1)
        for j, ok, y in S:
            b = np.digitize(cmd[ok, j], BE) - 1; c = y * np.exp(-2j * np.pi * F0 * t[ok])
            num += np.bincount(b, weights=c.real, minlength=len(BE) - 1)[:len(BE) - 1] + 1j * np.bincount(b, weights=c.imag, minlength=len(BE) - 1)[:len(BE) - 1]
            den += np.bincount(b, minlength=len(BE) - 1)[:len(BE) - 1]
        W[F0] = np.where(den > 0, num / np.maximum(den, 1), 0)
    rows = []
    for F0, ns in ((1.0, range(-10, 11)), (2.0, range(-6, 7))):
        for n in ns:
            f = F0 + n * FS; am, ap = [], []
            for j, ok, y in S:
                b = np.clip(np.digitize(cmd[ok, j], BE) - 1, 0, len(BE) - 2)
                syn = hp(np.real(2 * (W[1.0][b] * np.exp(2j * np.pi * t[ok]) + W[2.0][b] * np.exp(4j * np.pi * t[ok]))))
                e = np.exp(-2j * np.pi * f * t[ok]); am.append(2 * abs(np.mean(y * e))); ap.append(2 * abs(np.mean(syn * e)))
            rows.append((F0, n, np.mean(am), np.mean(ap)))
    a = np.array([[r[2], r[3]] for r in rows]); r = np.corrcoef(a[:, 0], a[:, 1])[0, 1]
    print(f"lat {la:+3d}: measured vs predicted sideband amplitude (m/s), corr {r:.3f}; "
          + "; ".join(f"{F0:.0f}{n:+d}: {m:.1f}/{p:.1f}" for F0, n, m, p in rows if abs(n) <= 8 and (F0 == 1.0 or abs(n) <= 3)), flush=True)
