#!/usr/bin/env python3
"""Carrington longitude of the sub-Earth point (L0, 'CRLN_OBS' for an observer at Earth's centre), computed from the
ephemeris for data with no solar-coordinate header (ground radio, 2026-09-26).
Definition (IAU / Carrington heliographic, as in SunPy's HGC frame): solar pole RA 286.13, Dec 63.87 (ICRS); prime
meridian W = 84.176 + 14.1844000 d (degrees, d = days since J2000.0 TDB), evaluated at the time light left the Sun
(observation time minus the Sun-Earth light time). L0 = heliographic longitude of the Sun-to-Earth direction.
Evaluated on an hourly grid and interpolated (L0 changes ~0.55 deg/h; linear interpolation error < 1e-4 deg).
Validated against SDO/AIA CRLN_OBS (see __main__).
Usage (library): L0_deg(t) with t in days since 2010-01-01 00:00 UTC.   (script): validates against comb1700_all.npz"""
import os, numpy as np
from astropy.time import Time
from astropy.coordinates import get_body_barycentric, solar_system_ephemeris
import astropy.units as u
A0, D0 = np.radians(286.13), np.radians(63.87)
CACHE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "carrington_L0_hourly.npz")
def _exact(t_days):
    tm = Time("2010-01-01T00:00:00", scale="utc") + t_days * u.day
    with solar_system_ephemeris.set("builtin"):
        e = get_body_barycentric("earth", tm).xyz.to(u.km).value; s = get_body_barycentric("sun", tm).xyz.to(u.km).value
    v = e - s; r = np.linalg.norm(v, axis=0); v = v / r                  # unit Sun->Earth, ICRS (equatorial)
    lt = r / 299792.458 / 86400.0                                         # light time, days
    d = (tm.tdb.jd - 2451545.0) - lt
    W = np.radians((84.176 + 14.1844000 * d) % 360.0)
    # Sun body frame: z = pole; x = ascending node of solar equator on the ICRS equator (RA = A0 + 90 deg)
    z = np.array([np.cos(D0) * np.cos(A0), np.cos(D0) * np.sin(A0), np.sin(D0)])
    x = np.array([np.cos(A0 + np.pi / 2), np.sin(A0 + np.pi / 2), 0.0]); y = np.cross(z, x)
    lon = np.arctan2(y @ v, x @ v)                                        # longitude from the node
    return np.degrees(lon - W) % 360.0
def L0_deg(t):
    t = np.asarray(t, float)
    if os.path.exists(CACHE):
        z = np.load(CACHE); g, L = z["t"], z["L0u"]
        if t.min() >= g[0] and t.max() <= g[-1]: return np.interp(t, g, L) % 360.0
    g = np.arange(np.floor(min(t.min(), -11323.0)) - 1, np.ceil(max(t.max(), 6200.0)) + 1, 1 / 24.0)   # 1979-2027
    L = np.unwrap(np.radians(_exact(g)), period=2 * np.pi); L = np.degrees(L)
    np.savez(CACHE, t=g, L0u=L)
    return np.interp(t, g, L) % 360.0
if __name__ == "__main__":
    import sys
    z = np.load(sys.argv[1] if len(sys.argv) > 1 else os.path.expanduser("~/sdo/comb1700_all.npz"))
    t, c = z["tobs"], z["crln"]; idx = np.linspace(0, len(t) - 1, 20000).astype(int)
    d = (L0_deg(t[idx]) - c[idx] + 180) % 360 - 180
    print(f"vs AIA CRLN_OBS, {len(idx)} frames 2010-2025: mean {d.mean():+.4f} deg, rms {d.std():.4f}, max |d| {np.abs(d).max():.4f} deg")
    print(f"phase error at harmonic 512: rms {512 * d.std() / 360:.3f} cycles")
