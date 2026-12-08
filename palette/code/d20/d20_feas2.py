# addendum to the D20 feasibility: the projected group test restricted to bright stars, and how many gold stars that leaves
import numpy as np, os
H = os.path.expanduser("~/d20/"); D = np.load(H + "feas_stars.npz"); p = np.load(os.path.expanduser("~/d18/prep/B/prep.npz"), allow_pickle=True)
out = open(H + "FEASIBILITY.txt", "a")
def P(s): print(s); out.write(s + "\n")
P("\nADDENDUM: BRIGHT SUBSETS (same analytic projection; class = 0.1-mag colour bin within the subset, bins with >= 20 stars)")
for gmax in (13.0, 14.0, 15.0, 99.0):
    m = np.isfinite(D["c"]) & (D["G"] < gmax); cb = np.floor(D["col"] / 0.1).astype(int); res = []; med = []
    for b in np.unique(cb[m]):
        q = m & (cb == b)
        if q.sum() >= 20: res.append(D["c"][q] - np.median(D["c"][q])); med.append(np.full(q.sum(), np.median(D["c"][q])))
    res = np.concatenate(res); cbar = np.median(np.concatenate(med)); s = 1.4826 * np.median(np.abs(res))
    ng = int((p["g"] < gmax).sum())
    P("  G < %4.1f: %5d stars here (%4.1f%%), %6d of the 210,737 pass-B gold stars | class median c %.3f | robust scatter %.3f | beyond 3 sigma %.1f%% | grey members needed for z = 6: k=16: %.0f, k=32: %.0f, k=64: %.0f" % (
        gmax, m.sum(), 100 * m.sum() / np.isfinite(D["c"]).sum(), ng, cbar, s, 100 * (np.abs(res) > 3 * s).mean(), *[6 * s * np.sqrt(k) / cbar for k in (16, 32, 64)]))
# noise budget: expected error of c from photon noise alone (renormalised BP, RP errors), against the measured one
ok = np.isfinite(D["c"]); sig = np.sqrt(np.maximum(D["sg"] ** 2 - D["eg"] ** 2, 1e-12))
pred = np.sqrt((D["rnB"] * D["eb"]) ** 2 + (D["rnR"] * D["er"]) ** 2) / (sig * np.sqrt(D["n"])) / D["att"]
P("  noise budget: predicted error of c from the BP and RP noise alone, median %.3f (measured formal %.3f): the limit is the BP/RP noise per transit against a G signal of median %.4f mag rms" % (np.median(pred[ok]), np.median(D["ec"][ok]), np.median(sig[ok])))
out.close()
