#!/usr/bin/env python3
"""D5 series + Solar Orbiter-centric clocks (D5_PREREG.txt SERIES, CLOCKS). Clock-free inputs ~/d5/red/*.npz (d5_stream.py).
1-min grid; series: log10 DISC 174, log10 DISC 304, colour = log10 DISC 174 - log10 DISC 304 (304 taken from the nearest
valid 304 image within 10 min), log10 RING 174, log10 RING 304; validity >= 99% (registered). Clocks as D4 prep_d4.py: carr =
-L/360 with L the unwrapped CRLN_OBS (interpolated between images), eq/core from carr + (W - W_CARR) te / 360, sidereal
W te / 360, te = t - DSUN_OBS/c. No p-mode clock (dt_pm = NaN). minbit = 3 x median cadence rounded up to whole 2 min.
-> ~/d5/ser_eui.npz (format of ~/d4/ser_<sc>.npz)."""
import os, sys, glob, numpy as np, datetime as dt
sys.path.insert(0, os.path.expanduser("~/radio")); import clocks_true as CT
B = os.path.expanduser("~/d5"); E2010 = dt.datetime(2010, 1, 1); C_AU_S = 499.004784; AU = 1.495978707e11
def load(desc):
    Z = []
    for f in sorted(glob.glob(f"{B}/red/{desc}_*.npz")):
        with np.load(f) as z: Z.append({k: z[k] for k in z.files})          # close each file (2,362 of them)
    cat = {k: np.concatenate([z[k] for z in Z]) for k in Z[0]}
    t = np.array([(dt.datetime.fromisoformat(s[:23]) - E2010).total_seconds() / 86400 if s else np.nan for s in cat["date"]])
    o = np.argsort(t); return {k: v[o] for k, v in cat.items()}, t[o]
A, tA = load("eui-fsi174-image"); Bx, tB = load("eui-fsi304-image")
def grid_vals(t, v, ok):
    m = ok & np.isfinite(v) & (v > 0) & np.isfinite(t); return np.round(t[m] * 1440 - 0.5).astype(np.int64), np.log10(v[m]), t[m]
a1, d174, ta = grid_vals(tA, A["disc"], A["disc_ok"] >= 0.99); b1, d304, tb = grid_vals(tB, Bx["disc"], Bx["disc_ok"] >= 0.99)
r1, r174, _ = grid_vals(tA, A["ring"], A["ring_ok"] >= 0.99); s1, r304, _ = grid_vals(tB, Bx["ring"], Bx["ring_ok"] >= 0.99)
j = np.clip(np.searchsorted(tb, ta), 1, len(tb) - 1); jj = np.where(np.abs(tb[j - 1] - ta) < np.abs(tb[j] - ta), j - 1, j)
near = np.abs(tb[jj] - ta) <= 10 / 1440; col = np.where(near, d174 - d304[jj], np.nan)
mins = np.unique(np.concatenate([a1, b1, r1, s1])); t = (mins + 0.5) / 1440; R = np.full((len(t), 5), np.nan, np.float32)
for c, (ix, v) in enumerate([(a1, d174), (b1, d304), (a1, col), (r1, r174), (s1, r304)]):
    R[np.searchsorted(mins, ix), c] = v
names = ["EUI FSI 174 disc", "EUI FSI 304 disc", "EUI FSI 174/304 disc colour", "EUI FSI 174 ring 1.05-1.5", "EUI FSI 304 ring 1.05-1.5"]
# Amendment 1: clocks from the JPL Horizons ephemeris of Solar Orbiter (hourly, gap-free; the D14 file), because unwrapping the
# headers' CRLN_OBS fails across observing gaps longer than ~2 weeks; CRLN_OBS is kept as a check (reported).
import astropy.units as u
from astropy.time import Time
from astropy.coordinates import SkyCoord, HeliocentricMeanEcliptic
from sunpy.coordinates import HeliographicCarrington
E = np.load(os.path.expanduser("~/d14/eph_solo_horizons.npz")); tte = Time(E["jd_tdb"], format="jd", scale="tdb"); xyz = E["xyz_au_eclj2000_heliocentric"]
c = SkyCoord(x=xyz[:, 0] * u.AU, y=xyz[:, 1] * u.AU, z=xyz[:, 2] * u.AU, representation_type="cartesian", frame=HeliocentricMeanEcliptic(equinox="J2000", obstime=tte))
hgc = c.transform_to(HeliographicCarrington(observer="self", obstime=tte)); th = (tte.utc - Time("2010-01-01T00:00:00", scale="utc")).to_value(u.day)
Lh = np.degrees(np.unwrap(hgc.lon.to_value(u.rad))); rh = hgc.radius.to_value(u.AU); o = np.argsort(th); th, Lh, rh = th[o], Lh[o], rh[o]
Lm = np.interp(t, th, Lh); r_au = np.interp(t, th, rh); te = t - r_au * C_AU_S / 86400.0
tt = np.concatenate([tA, tB]); Lhdr = np.concatenate([A["crln"], Bx["crln"]]); g = np.isfinite(tt) & np.isfinite(Lhdr)
dL = ((np.interp(tt[g], th, Lh) - Lhdr[g] + 180) % 360) - 180
print(f"  check: Horizons vs header CRLN_OBS, median |dL| {np.median(np.abs(dL)):.4f} deg, 99th pct {np.percentile(np.abs(dL), 99):.4f} deg")
carr = -Lm / 360.0; Bc = {}
for cname, W in CT.SID.items():
    Bc[cname] = carr + (W - CT.W_CARR) * te / 360.0 if cname != "carr" else carr
    Bc[cname + "S"] = W * te / 360.0
cad = np.median(np.diff(np.unique(np.concatenate([a1, b1])))) / 1440.0                      # median cadence (days)
minbit = np.ceil(3 * cad * 1440 / 2) * 2 / 1440
np.savez(f"{B}/ser_eui.npz", t=t, R=R, names=np.array(names), kind="waves", minbit=minbit, **{f"base_{k}": v for k, v in Bc.items()},
         dt_pm=np.full(len(t), np.nan), r_au=r_au, L_sc_deg=Lm % 360)
rate = {k: (v[-1] - v[0]) / (t[-1] - t[0]) for k, v in Bc.items()}
print(f"EUI: {len(t)} minutes {t[0]:.1f}..{t[-1]:.1f} d; series finite fractions {np.round(np.isfinite(R).mean(0), 4)}; "
      f"174 images {len(d174)}, 304 {len(d304)}, colour pairs {int(near.sum())}; median cadence {cad * 1440:.1f} min -> minbit {minbit * 1440:.0f} min; r {r_au.min():.3f}-{r_au.max():.3f} AU")
print("  mean clock periods (d): " + ", ".join(f"{k} {1 / v:.3f}" for k, v in rate.items()) + "  (Earth: carr 27.2753)")
