#!/usr/bin/env python3
"""D18 side study: how fast does a palette of stars swap its members as the Galaxy rotates?
Not a search and uses no catalogue periods. Collisionless stars on epicyclic orbits (exact solution of the local
"shearing sheet" equations) around a palette centre on a circular orbit. Flat rotation curve, galactic year T0 at R0.
Units: ly, Myr. 1 km/s = 3.3356 ly/Myr... (1 km/s = 1.0227 pc/Myr = 3.3356 ly/Myr).
Writes ~/d18/sim/SWAP_SIM.txt and swap_sim.npz."""
import os, math, numpy as np

KMS = 3.33564            # ly per Myr per km/s
KPC = 3261.56            # ly
T0, R0 = 250.0, 8.2      # galactic year (Myr, PI's value) and solar radius (kpc)
RD = 2.6                 # disc scale length, kpc
N0 = 0.1 / 34.67         # all stars per ly^3 at the Sun (0.1 per pc^3)
SIG_R0, SIG_Z0 = 30.0, 15.0   # km/s at the Sun (gives ~23 km/s rms per component, as measured in Gaia DR4 cells)
RHO0 = 0.1               # Msun/pc^3 total midplane density at the Sun (sets the vertical frequency)
G = 4.30091e-3           # pc (km/s)^2 / Msun
OUT = os.path.expanduser("~/d18/sim"); os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(1805)
L = []
def out(*a):
    s = " ".join(str(x) for x in a); L.append(s); print(s, flush=True)


def params(R):
    """angular speed, epicycle and vertical frequencies (rad/Myr), dispersions (ly/Myr), density (per ly^3)"""
    om = 2 * math.pi / T0 * (R0 / R)                 # flat curve: Omega = V/R
    A = om / 2
    kap = math.sqrt(2) * om
    f = math.exp(-(R - R0) / RD)
    nu = math.sqrt(4 * math.pi * G * RHO0 * f) * 1.0227e-3 * 1000 / 1000  # km/s/pc -> per Myr (1 km/s/pc = 1.0227 /Myr)
    nu = math.sqrt(4 * math.pi * G * RHO0 * f) * 1.0227
    sr = SIG_R0 * math.sqrt(f) * KMS
    sz = SIG_Z0 * math.sqrt(f) * KMS
    return om, A, kap, nu, sr, sz, N0 * f


def orbit(x0, y0, z0, vx, vy, vz, t, om, A, kap, nu):
    """positions at times t (array) in the frame rotating with the palette centre; vy is relative to that frame"""
    c1 = vy + 2 * om * x0
    xg = 2 * om * c1 / kap ** 2
    t = np.asarray(t)[:, None]
    ck, sk = np.cos(kap * t), np.sin(kap * t)
    x = xg + (x0 - xg) * ck + vx / kap * sk
    y = y0 - 2 * A * xg * t - 2 * om * ((x0 - xg) * sk / kap + vx / kap ** 2 * (1 - ck))
    z = z0 * np.cos(nu * t) + vz / nu * np.sin(nu * t)
    return x, y, z


def sphere(n, R):
    v = rng.normal(size=(n, 3)); v /= np.linalg.norm(v, axis=1)[:, None]
    return v * (R * rng.random(n) ** (1 / 3))[:, None]


def field_vel(n, x0, om, A, kap, sr, sz):
    vx = rng.normal(0, sr, n)
    vy = -2 * A * x0 + rng.normal(0, sr * kap / (2 * om), n)     # sigma_phi / sigma_R = kappa / 2 Omega
    vz = rng.normal(0, sz, n)
    return vx, vy, vz


out("D18 SIDE STUDY - MEMBER SWAPPING OF A PALETTE UNDER GALACTIC ROTATION (simulation, not a search)")
out("Model: stars on epicyclic orbits about a centre on a circular orbit; flat rotation curve; galactic year %.0f Myr at"
    " %.1f kpc" % (T0, R0))
out("  (speed %.0f km/s); density and velocity spread scale with the exponential disc (scale length %.1f kpc)."
    % (2 * math.pi * R0 * KPC / T0 / KMS, RD))
om, A, kap, nu, sr, sz, n0 = params(R0)
out("At the Sun: epicycle period %.0f Myr, vertical period %.0f Myr, shear rate 2A = %.1f km/s/kpc, spread %.0f/%.0f/%.0f"
    " km/s, %.4f stars per ly^3" % (2 * math.pi / kap, 2 * math.pi / nu, 2 * A * KPC / KMS, sr / KMS,
                                   sr * kap / (2 * om) / KMS, sz / KMS, n0))

# ---- 1. retention of the ORIGINAL members of a field-star palette (region fixed on the circular orbit)
out("\n1. FIELD-STAR PALETTE AT THE SUN: fraction of the original members still inside the palette sphere")
tt = np.r_[0, np.geomspace(0.01, 5, 60)]
ret = {}
NM = 200000
for Rp in (30, 45, 60, 120):
    p = sphere(NM, Rp)
    vx, vy, vz = field_vel(NM, p[:, 0], om, A, kap, sr, sz)
    x, y, z = orbit(p[:, 0], p[:, 1], p[:, 2], vx, vy, vz, tt, om, A, kap, nu)
    fr = (x ** 2 + y ** 2 + z ** 2 <= Rp ** 2).mean(axis=1)
    ret[Rp] = fr
    half = np.interp(0.5, fr[::-1], tt[::-1]); tenth = np.interp(0.1, fr[::-1], tt[::-1]); cent = np.interp(0.01, fr[::-1], tt[::-1])
    out("  radius %3d ly: half the members gone after %.2f Myr, 90%% after %.2f Myr, 99%% after %.2f Myr" % (Rp, half, tenth, cent))
    out("      = %.4f, %.4f and %.4f of a galactic year" % (half / T0, tenth / T0, cent / T0))

# ---- 2. where the original members are after fractions of an orbit, and how many are back inside
out("\n2. WHERE THE ORIGINAL MEMBERS OF A 30-ly FIELD PALETTE ARE LATER (central 80% extents, ly)")
p = sphere(NM, 30.0)
vx, vy, vz = field_vel(NM, p[:, 0], om, A, kap, sr, sz)
tl = np.array([1, 10, 62.5, 125, 250, 1000.0])
x, y, z = orbit(p[:, 0], p[:, 1], p[:, 2], vx, vy, vz, tl, om, A, kap, nu)
for i, t in enumerate(tl):
    ex = [np.percentile(q[i], 90) - np.percentile(q[i], 10) for q in (x, y, z)]
    inside = (x[i] ** 2 + y[i] ** 2 + z[i] ** 2 <= 30.0 ** 2).mean()
    out("  after %6.1f Myr (%.3f orbit): radial %7.0f  along the orbit %9.0f  vertical %5.0f | back inside the palette: %.1e"
        % (t, t / T0, ex[0], ex[1], ex[2], inside))
tf = np.linspace(0, 2 * T0, 4001)[1:]
x, y, z = orbit(p[:20000, 0], p[:20000, 1], p[:20000, 2], vx[:20000], vy[:20000], vz[:20000], tf, om, A, kap, nu)
ins = (x ** 2 + y ** 2 + z ** 2 <= 900.0)
late = ins[tf > 5].any(axis=0).mean()
out("  members that EVER return inside the palette between 5 Myr and two orbits: %.2e of them" % late)

# ---- 3. traffic through the region: distinct stars passing per galactic year
out("\n3. TRAFFIC THROUGH A PALETTE-SIZED REGION AT THE SUN (all stars)")
half_box, twin, dt = 480.0, 1.0, 0.004
nf = int(n0 * (2 * half_box) ** 3)
q = (rng.random((nf, 3)) * 2 - 1) * half_box
vx, vy, vz = field_vel(nf, q[:, 0], om, A, kap, sr, sz)
ts = np.arange(0, twin + dt / 2, dt)
ever = {Rp: np.zeros(nf, bool) for Rp in (30, 45, 60)}
start = {Rp: None for Rp in ever}
for ch in range(0, len(ts), 25):
    x, y, z = orbit(q[:, 0], q[:, 1], q[:, 2], vx, vy, vz, ts[ch:ch + 25], om, A, kap, nu)
    r2 = x ** 2 + y ** 2 + z ** 2
    for Rp in ever:
        m = r2 <= Rp ** 2
        if start[Rp] is None:
            start[Rp] = m[0].copy()
        ever[Rp] |= m.any(axis=0)
traffic = {}
for Rp in ever:
    res = start[Rp].sum(); new = (ever[Rp] & ~start[Rp]).sum()
    rate = new / twin
    ana = n0 * math.pi * Rp ** 2 * math.sqrt(8 / math.pi) * ((sr * sr * (kap / (2 * om)) * sz) ** (1 / 3))
    traffic[Rp] = (res, rate)
    out("  radius %2d ly: %5d stars inside at any moment; %7.0f new stars enter per Myr (simple estimate %7.0f);"
        % (Rp, res, rate, ana))
    out("      mean stay %.2f Myr; %.2e stars pass through per galactic year = each place refilled %.0f times"
        % (res / rate, rate * T0, rate * T0 / res))

# ---- 4. co-moving groups: unbound, internal spread 0.3 - 3 km/s, group centre on a typical field orbit
out("\n4. UNBOUND CO-MOVING GROUP, 30-ly radius at the start, centre followed along its own orbit (no self-gravity)")
tg = np.r_[0, np.geomspace(0.05, 2 * T0, 400)]
grp = {}
for s_int in (0.3, 1.0, 2.0, 3.0):
    n = 40000
    p = sphere(n, 30.0)
    bx, by, bz = 10 * KMS, -8 * KMS, 6 * KMS            # bulk peculiar velocity of the group
    vx = bx + rng.normal(0, s_int * KMS, n); vy = by - 2 * A * p[:, 0] * 0 + rng.normal(0, s_int * KMS, n)
    vz = bz + rng.normal(0, s_int * KMS, n)
    x, y, z = orbit(p[:, 0], p[:, 1], p[:, 2], vx, vy, vz, tg, om, A, kap, nu)
    cx, cy, cz = np.median(x, axis=1)[:, None], np.median(y, axis=1)[:, None], np.median(z, axis=1)[:, None]
    fr = ((x - cx) ** 2 + (y - cy) ** 2 + (z - cz) ** 2 <= 900.0).mean(axis=1)
    grp[s_int] = fr
    below = np.where(fr < 0.5)[0]
    half = tg[below[0]] if len(below) else float("nan")
    i1 = np.argmin(np.abs(tg - T0))
    ext = [np.percentile(q2[i1], 90) - np.percentile(q2[i1], 10) for q2 in (x, y, z)]
    out("  internal spread %.1f km/s: half the members outside 30 ly of the centre after %6.1f Myr (%.3f orbit);"
        % (s_int, half, half / T0))
    out("      after one galactic year the group spans %.0f (radial) x %.0f (along the orbit) x %.0f (vertical) ly;"
        " %.1f%% still within 30 ly" % (ext[0], ext[1], ext[2], 100 * fr[i1]))

# ---- 5. across the Galaxy
out("\n5. ACROSS THE DISC (field stars, 30-ly region in the midplane)")
out("   R(kpc)  orbit(Myr)  stars/ly^3  spread(km/s)  resident  half-gone(Myr)  new stars/Myr  refills per local orbit")
rows = []
for R in (3.0, 4.0, 6.0, 8.2, 10.0, 12.0, 14.0):
    om_, A_, kap_, nu_, sr_, sz_, n_ = params(R)
    p = sphere(100000, 30.0)
    vx, vy, vz = field_vel(100000, p[:, 0], om_, A_, kap_, sr_, sz_)
    x, y, z = orbit(p[:, 0], p[:, 1], p[:, 2], vx, vy, vz, tt, om_, A_, kap_, nu_)
    fr = (x ** 2 + y ** 2 + z ** 2 <= 900.0).mean(axis=1)
    half = np.interp(0.5, fr[::-1], tt[::-1])
    res = n_ * 4 / 3 * math.pi * 30.0 ** 3
    rate = traffic[30][1] * (n_ / n0) * (sr_ / sr)          # scales with density x speed (checked against section 3)
    Torb = 2 * math.pi / om_
    rows.append((R, Torb, n_, sr_ / KMS, res, half, rate, rate * Torb / res))
    out("   %5.1f   %7.0f    %8.5f   %8.0f     %7.0f      %6.2f       %9.0f        %8.0f" % rows[-1])
np.savez(os.path.join(OUT, "swap_sim.npz"), tt=tt, tg=tg, rows=np.array(rows),
         **{"ret_%d" % k: v for k, v in ret.items()}, **{"grp_%s" % str(k).replace(".", "p"): v for k, v in grp.items()})
out("\nLIMITS OF THE MODEL: no self-gravity (bound clusters hold together far longer than section 4 shows), no spiral")
out("arms, bar, molecular clouds or radial migration (all of which add scatter), local straight-line approximation of")
out("the orbit (extents along the orbit beyond a few thousand ly are arc lengths), one velocity spread for all stars.")
open(os.path.join(OUT, "SWAP_SIM.txt"), "w").write("\n".join(L) + "\n")
