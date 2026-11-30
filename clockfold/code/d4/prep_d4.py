#!/usr/bin/env python3
"""D4 series + spacecraft-centric clock phases (D4_PREREG.txt). Clock-free inputs: ~/d4/red/*.npz (reduce_d4.py) and the
ephemerides (PSP: JPL Horizons, ~/d4/eph_psp_horizons.npz; SolO: SC_POS_HCI from its own files). Writes ~/d4/ser_<sc>.npz:
t (reception time, days since 2010-01-01 UTC), R (minutes x series, log10 flux band means), names, kind="waves",
minbit = 2 min, base_<clock> for the six rotation clocks (spacecraft view; sidereal at emission time), dt_pm (days to add
to t for the GOLF p-mode phase: -tau_sc + tau_L1), r_au, L_sc_deg. Usage: prep_d4.py psp|solo"""
import os, sys, numpy as np
os.environ.setdefault("OMP_NUM_THREADS", "4")
import astropy.units as u
from astropy.time import Time
from astropy.coordinates import SkyCoord, HeliocentricMeanEcliptic
from sunpy.coordinates import HeliographicCarrington, HeliocentricInertial, get_earth
sys.path.insert(0, os.path.expanduser("~/radio")); import clocks_true as CT
SC_ = sys.argv[1]; D = os.path.expanduser("~/d4"); E2010 = Time("2010-01-01T00:00:00", scale="utc")
LT_S_PER_AU = 499.004784
PROD = {"psp": [("lfr", "psp_fld_l3_rfs_lfr"), ("hfr", "psp_fld_l3_rfs_hfr")], "solo": [("tnr", "solo_l3_rpw-tnr-surv"), ("hfr", "solo_l3_rpw-hfr-surv")]}[SC_]
Z = {k: np.load(f"{D}/red/{p}.npz") for k, p in PROD}
mins = np.union1d(*[np.round(Z[k]["t"] * 1440 - 0.5).astype(np.int64) for k, _ in PROD]); t = (mins + 0.5) / 1440
cols, names = [], []
for k, _ in PROD:
    z = Z[k]; X = z["X"]; e = z["edges"]; idx = np.searchsorted(mins, np.round(z["t"] * 1440 - 0.5).astype(np.int64))
    nver = X.shape[2] if X.ndim == 3 else 1
    for b in range(8):
        for v in range(nver):
            col = np.full(len(t), np.nan, np.float32); col[idx] = X[:, b, v] if X.ndim == 3 else X[:, b]; cols.append(col)
            names.append(f"{SC_.upper()} {k.upper()} {e[b]/1e3:.0f}-{e[b+1]/1e3:.0f} kHz" + (f" ch{v}" if nver > 1 else ""))
R = np.stack(cols, 1)
# ---- ephemeris -> Carrington longitude of the spacecraft (observer = itself) and distance, hourly, then to minutes
if SC_ == "psp":
    E = np.load(f"{D}/eph_psp_horizons.npz"); tt = Time(E["jd_tdb"], format="jd", scale="tdb"); xyz = E["xyz_au_eclj2000_heliocentric"]
    c = SkyCoord(x=xyz[:, 0] * u.AU, y=xyz[:, 1] * u.AU, z=xyz[:, 2] * u.AU, representation_type="cartesian",
                 frame=HeliocentricMeanEcliptic(equinox="J2000", obstime=tt))
    th = (tt.utc - E2010).to_value(u.day)
else:
    p = np.load(f"{D}/red/solo_l3_rpw-tnr-surv.npz"); tp, P = p["t"], p["pos_hci_km"]; ok = np.isfinite(P).all(1)
    hh = np.unique(np.floor(tp[ok] * 24)); sel = np.searchsorted(tp[ok], (hh + 0.5) / 24).clip(0, ok.sum() - 1)
    th = tp[ok][sel]; P = P[ok][sel]; tt = E2010 + th * u.day
    c = SkyCoord(x=P[:, 0] * u.km, y=P[:, 1] * u.km, z=P[:, 2] * u.km, representation_type="cartesian", frame=HeliocentricInertial(obstime=tt))
hgc = c.transform_to(HeliographicCarrington(observer="self", obstime=tt))
Lh = np.degrees(np.unwrap(hgc.lon.to_value(u.rad))); rh = hgc.radius.to_value(u.AU)
earth = get_earth(tt); re_h = earth.radius.to_value(u.AU)
o = np.argsort(th); th, Lh, rh, re_h = th[o], Lh[o], rh[o], re_h[o]
inside = (t >= th[0]) & (t <= th[-1])
L = np.interp(t, th, Lh); r = np.interp(t, th, rh); re = np.interp(t, th, re_h)
tau_d = r * LT_S_PER_AU / 86400.0; te = t - tau_d
B = {}
carr = -L / 360.0
for cname, W in CT.SID.items():
    B[cname] = carr + (W - CT.W_CARR) * te / 360.0 if cname != "carr" else carr
    B[cname + "S"] = W * te / 360.0
dt_pm = -tau_d + 0.99 * re * LT_S_PER_AU / 86400.0
R[~inside] = np.nan
np.savez(f"{D}/ser_{SC_}.npz", t=t, R=R, names=np.array(names), kind="waves", minbit=2 / 1440,
         **{f"base_{k}": v for k, v in B.items()}, dt_pm=dt_pm, r_au=r, L_sc_deg=L % 360)
rate = {k: (v[-1] - v[0]) / (t[-1] - t[0]) for k, v in B.items()}
print(f"{SC_}: {len(t)} minutes {t[0]:.1f}..{t[-1]:.1f} d, {R.shape[1]} series, finite {np.isfinite(R).mean():.3f}; r {r.min():.3f}-{r.max():.3f} AU; "
      f"light-time shift for p-mode {dt_pm.min()*86400:.0f}..{dt_pm.max()*86400:.0f} s")
print("  mean clock periods (d): " + ", ".join(f"{k} {1/v:.3f}" for k, v in rate.items()) + "  (Earth: carr 27.2753)")
