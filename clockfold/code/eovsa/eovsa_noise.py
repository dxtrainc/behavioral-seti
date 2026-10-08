#!/usr/bin/env python3
"""EOVSA pilot, clock-free characterisation (2026-09-27), before the fold is pre-registered.
Per baseline, band and polarization over the pilot week:
  - coherence: fraction of scans whose 10-s phase, after removing the scan mean, has rms < 30 deg (the selection rule
    proposed for the registration); only such (baseline, band, pol) series are used below
  - within-scan 10-s phase noise -> delay noise in ps (phase / (2 pi f))
  - scan-to-scan continuity: phase jump from the last 60 s of a scan to the first 60 s of the next, against the
    within-scan 60-s differences (continuous phase: jumps look like ordinary differences)
  - phase structure function D(tau) = <(phi(t+tau) - phi(t))^2>^(1/2) within scans (10 s .. scan length)
No clock is used.
Usage: eovsa_noise.py REDDIR"""
import sys, glob, os, numpy as np
RD = sys.argv[1]
files = sorted(glob.glob(os.path.join(RD, "IDB*.npz")))
scans = []
for f in files:
    z = np.load(f)
    if str(z["source"]) != "Sun": continue
    scans.append((z["t10"], z["bl"], z["V"], z["fc"]))
print(f"{len(scans)} solar scans of {len(files)}; scan lengths (10-s bins): median {np.median([len(s[0]) for s in scans]):.0f}")
gaps = np.array([(scans[i + 1][0][0] - scans[i][0][-1]) * 86400 for i in range(len(scans) - 1)])
print(f"gaps between consecutive scans: median {np.median(gaps):.0f} s, 90% < {np.percentile(gaps, 90):.0f} s")
fc = scans[0][3]; bls = [tuple(b) for b in scans[0][1]]
res = {}
for bi, bl in enumerate(bls):
    for pi in range(2):
        for k in range(4):
            coh, rms, jumps, d60, sf = 0, [], [], [], {}
            prev_end = None
            for t, b, V, _ in scans:
                if bi >= len(b) or tuple(b[bi]) != bl: prev_end = None; continue
                v = V[:, bi, pi, k]; ok = np.isfinite(v) & (np.abs(v) > 0)
                if ok.sum() < 12: prev_end = None; continue
                ph = np.unwrap(np.angle(v[ok])); r = ph - ph.mean(); s = np.std(r)
                if s < np.radians(30):
                    coh += 1; rms.append(s)
                    if len(ph) >= 12: d60.extend(list(ph[6:] - ph[:-6]))
                    for lag in (1, 3, 6, 18, 30):
                        if len(ph) > lag: sf.setdefault(lag, []).extend(list(ph[lag:] - ph[:-lag]))
                    if prev_end is not None: jumps.append(np.angle(np.exp(1j * (ph[:6].mean() - prev_end))))
                    prev_end = ph[-6:].mean()
                else:
                    prev_end = None
            res[(bl, pi, k)] = dict(coh=coh, rms=np.array(rms), jumps=np.array(jumps), d60=np.array(d60), sf={l: np.array(v) for l, v in sf.items()})
nsc = len(scans)
print(f"\ncoherence rule: 10-s phase rms (scan mean removed) < 30 deg")
for k in range(4):
    good = [(key, r) for key, r in res.items() if key[2] == k and r["coh"] >= 0.5 * nsc]
    print(f"\n== band {k} ({fc[k]:.2f} GHz): {len(good)} of {sum(1 for key in res if key[2]==k)} (baseline, pol) series coherent in >= half the scans")
    if not good: continue
    rms = np.concatenate([r["rms"] for _, r in good]); dps = rms / (2 * np.pi * fc[k] * 1e9) * 1e12
    print(f"   within-scan 10-s phase rms: median {np.degrees(np.median(rms)):.1f} deg = {np.median(dps):.2f} ps (quartiles {np.percentile(dps,25):.2f}-{np.percentile(dps,75):.2f} ps)")
    J = np.concatenate([r["jumps"] for _, r in good]); D = np.concatenate([r["d60"] for _, r in good])
    if len(J) and len(D):
        print(f"   scan-to-scan phase jump: rms {np.degrees(np.std(J)):.1f} deg vs within-scan 60-s difference rms {np.degrees(np.std(D)):.1f} deg "
              f"({'CONTINUOUS' if np.std(J) < 3 * np.std(D) else 'NOT continuous: phase resets between scans'})")
    line = []
    for lag in (1, 3, 6, 18, 30):
        a = np.concatenate([r["sf"].get(lag, np.array([])) for _, r in good])
        if len(a): line.append(f"{lag*10}s {np.sqrt(np.mean(a**2))/(2*np.pi*fc[k]*1e9)*1e12:.1f}ps")
    print("   phase structure function (as delay): " + ", ".join(line))
