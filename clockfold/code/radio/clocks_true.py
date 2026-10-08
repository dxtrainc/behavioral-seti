"""Rotation clocks for the clock erratum (ERRATUM_CLOCKS_PREREG.txt): synodic clocks follow Earth's TRUE orbit through the
ephemeris Carrington phase, phase = phic + (W - W_CARR) t / 360 (W sidereal deg/d, t days); sidereal twins are W t / 360."""
import math
W_CARR, W_EQ, W_CORE = 14.1844, 14.713, 430e-9 * 86400 * 360
SID = {"carr": W_CARR, "eq": W_EQ, "core": W_CORE}
RATE = {c: (W - 0.9856) / 360.0 for c, W in SID.items()}; RATE["carr"] = 1 / 27.2753
RATE.update({c + "S": W / 360.0 for c, W in SID.items()})             # mean cycles/day for every clock
INJ = ("carr", "eq", "eqS")                                           # injection clocks (erratum item c)
def bases(t, phic):
    B = {c: phic + (W - W_CARR) * t / 360.0 for c, W in SID.items()}
    B.update({c + "S": t * W / 360.0 for c, W in SID.items()}); return B
def k_same(c, k_carr):
    """harmonic of clock c with the period of Carrington harmonic k_carr"""
    return int(round(k_carr * RATE["carr"] / RATE[c]))
def w_local(lat_deg):
    s2 = math.sin(math.radians(lat_deg))**2; return 14.713 - 2.396 * s2 - 1.787 * s2 * s2
