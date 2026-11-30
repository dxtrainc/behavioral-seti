#!/usr/bin/env python3
"""D14 reduction + series + Solar Orbiter-centric clocks (D14_PREREG.txt SERIES, CLOCKS; clock-free).
Per day: STIX QL light curve rates (counts / integration) per band at 4 s; samples with rcr > 0 (attenuator / rate control)
and samples within 30 min of a flare-flag sample (flare_progress > 0) removed; 1-min means where >= 12 of 15 samples remain;
log10. Background detector: 8-s samples, the same flare/rcr-time mask, >= 6 per minute. Clocks from JPL Horizons (D4 code
path for PSP): Carrington longitude of Solar Orbiter (observer = itself) -> carr, eq, core; sidereal at emission time.
-> ~/d14/ser_stix.npz (5 solar bands; counted) and ~/d14/ser_stixbkg.npz (5 background bands; control)."""
import os, sys, glob, numpy as np, datetime as dt
import astropy.units as u
from astropy.io import fits
from astropy.time import Time
from astropy.coordinates import SkyCoord, HeliocentricMeanEcliptic
from sunpy.coordinates import HeliographicCarrington
sys.path.insert(0, os.path.expanduser("~/radio")); import clocks_true as CT
D = os.path.expanduser("~/d14"); E2010 = dt.datetime(2010, 1, 1); LT_S_PER_AU = 499.004784
def tsec(h):
    t0 = dt.datetime.fromisoformat(h[0].header["DATE-BEG"][:23]); d = h["DATA"].data
    return (t0 - E2010).total_seconds() + np.asarray(d["time"], float) / 100.0, d
def day(fl, fb, ff):
    tL, dL = tsec(fits.open(fl)); tB, dB = tsec(fits.open(fb)); tF, dF = tsec(fits.open(ff))
    bad = np.asarray(dL["rcr"]) > 0
    flare_t = np.concatenate([tF[np.asarray(dF["flare_progress"]) > 0], tL[bad]])
    def masked(t):
        if not len(flare_t): return np.zeros(len(t), bool)
        s = np.sort(flare_t); i = np.searchsorted(s, t); lo = np.abs(t - s[np.clip(i - 1, 0, len(s) - 1)]); hi = np.abs(s[np.clip(i, 0, len(s) - 1)] - t)
        return np.minimum(lo, hi) <= 1800.0
    rL = np.asarray(dL["counts"], float) / (np.asarray(dL["timedel"], float)[:, None] / 100.0); okL = ~masked(tL) & ~bad
    rB = np.asarray(dB["counts"], float) / (np.asarray(dB["timedel"], float)[:, None] / 100.0); okB = ~masked(tB)
    def minutes(t, r, ok, need):
        m = np.floor(t[ok] / 60.0).astype(np.int64); u_, inv, cnt = np.unique(m, return_inverse=True, return_counts=True)
        s = np.zeros((len(u_), r.shape[1])); np.add.at(s, inv, r[ok]); keep = cnt >= need
        return u_[keep], s[keep] / cnt[keep][:, None]
    return minutes(tL, rL, okL, 12), minutes(tB, rB, okB, 6), int((~okL).sum()), len(tL)
LC = sorted(glob.glob(f"{D}/data/stix-ql-lightcurve/*.fits"))
key = lambda p: p.split("_")[-2]
BK = {key(p): p for p in glob.glob(f"{D}/data/stix-ql-background/*.fits")}; FF = {key(p): p for p in glob.glob(f"{D}/data/stix-ql-flareflag/*.fits")}
SL, SB = {}, {}; nmask = ntot = 0; nday = 0
for p in LC:
    k = key(p)
    if k not in BK or k not in FF: continue
    try: (mL, vL), (mB, vB), nm, nt = day(p, BK[k], FF[k])
    except Exception as e: print("skip", k, repr(e)[:80]); continue
    nmask += nm; ntot += nt; nday += 1
    for m, v in zip(mL, vL): SL[m] = v
    for m, v in zip(mB, vB): SB[m] = v
E = np.load(f"{D}/eph_solo_horizons.npz"); tt = Time(E["jd_tdb"], format="jd", scale="tdb"); xyz = E["xyz_au_eclj2000_heliocentric"]
c = SkyCoord(x=xyz[:, 0] * u.AU, y=xyz[:, 1] * u.AU, z=xyz[:, 2] * u.AU, representation_type="cartesian", frame=HeliocentricMeanEcliptic(equinox="J2000", obstime=tt))
hgc = c.transform_to(HeliographicCarrington(observer="self", obstime=tt)); th = (tt.utc - Time("2010-01-01T00:00:00", scale="utc")).to_value(u.day)
Lh = np.degrees(np.unwrap(hgc.lon.to_value(u.rad))); rh = hgc.radius.to_value(u.AU); o = np.argsort(th); th, Lh, rh = th[o], Lh[o], rh[o]
def write(S, fn, names):
    mins = np.array(sorted(S)); t = (mins + 0.5) / 1440.0; V = np.array([S[m] for m in mins])
    R = np.where(V > 0, np.log10(np.where(V > 0, V, 1)), np.nan).astype(np.float32)
    inside = (t >= th[0]) & (t <= th[-1]); R[~inside] = np.nan
    L = np.interp(t, th, Lh); r = np.interp(t, th, rh); te = t - r * LT_S_PER_AU / 86400.0; carr = -L / 360.0; Bc = {}
    for cname, W in CT.SID.items():
        Bc[cname] = carr + (W - CT.W_CARR) * te / 360.0 if cname != "carr" else carr
        Bc[cname + "S"] = W * te / 360.0
    np.savez(f"{D}/{fn}", t=t, R=R, names=np.array(names), kind="waves", minbit=4 / 1440, **{f"base_{k}": v for k, v in Bc.items()},
             dt_pm=np.full(len(t), np.nan), r_au=r, L_sc_deg=L % 360)
    rate = {k: (v[-1] - v[0]) / (t[-1] - t[0]) for k, v in Bc.items()}
    print(f"{fn}: {len(t)} minutes {t[0]:.1f}..{t[-1]:.1f} d; finite {np.round(np.isfinite(R).mean(0), 3)}; r {r.min():.3f}-{r.max():.3f} AU; "
          "periods (d) " + ", ".join(f"{k} {1 / v:.3f}" for k, v in rate.items()))
bands = ["4-10", "10-15", "15-25", "25-50", "50-84"]
write(SL, "ser_stix.npz", [f"STIX {b} keV" for b in bands]); write(SB, "ser_stixbkg.npz", [f"STIX BKG {b} keV" for b in bands])
print(f"days {nday}; 4-s samples masked (flare +-30 min or rcr) {nmask} of {ntot} ({nmask / max(ntot, 1) * 100:.1f}%)")
