#!/usr/bin/env python3
"""D7 EVE level-2B spectrum reader (EVS_L2B_*.fit.gz), written from EVE_L2_V8_README.pdf (LASP), Tables 14-16:
HDUs SpectrumMeta (WAVELENGTH, ACCURACY), SpectrumUnits, Spectrum (TAI, YYYYDOY, SOD, FLAGS, SC_FLAGS, INT_TIME, IRRADIANCE[nbin],
COUNT_RATE[nbin], PRECISION[nbin], BIN_FLAGS[nbin]). Fill: IRRADIANCE -1.0 and BIN_FLAGS 255 = missing; FLAGS bit0 MEGS-A missing,
bit1 MEGS-B missing; SC_FLAGS 0 = clear (low nibble: eclipse/transit enumeration; 32 = pointing > 1 arcmin off Sun centre).
Column names are matched case-insensitively. write_synthetic() writes a file in the same layout (for tests on synthetic data)."""
import numpy as np
from astropy.io import fits
def _col(t, name):
    for c in t.columns.names:
        if c.upper() == name: return np.asarray(t[c])
    raise KeyError(name)
def read_evs(path):
    with fits.open(path, memmap=False) as h:
        meta = h["SpectrumMeta"].data; sp = h["Spectrum"].data
        lam = _col(meta, "WAVELENGTH").astype(np.float64).ravel()
        out = dict(lam=lam, tai=_col(sp, "TAI").astype(np.float64), yyyydoy=_col(sp, "YYYYDOY").astype(np.int64),
                   sod=_col(sp, "SOD").astype(np.float64), flags=_col(sp, "FLAGS").astype(np.uint8),
                   sc_flags=_col(sp, "SC_FLAGS").astype(np.uint8), irr=_col(sp, "IRRADIANCE").astype(np.float32),
                   prec=_col(sp, "PRECISION").astype(np.float32), bin_flags=_col(sp, "BIN_FLAGS").astype(np.uint8))
    out["good"] = (out["irr"] > 0) & (out["bin_flags"] == 0)                     # per minute x bin
    out["megs_a_missing"] = (out["flags"] & 1) > 0; out["megs_b_missing"] = (out["flags"] & 2) > 0
    out["sc_clear"] = out["sc_flags"] == 0
    return out
def write_synthetic(path, lam, tai, yyyydoy, sod, irr, flags=None, sc_flags=None, prec=None, bin_flags=None):
    n, nb = irr.shape
    flags = np.zeros(n, np.uint8) if flags is None else flags; sc_flags = np.zeros(n, np.uint8) if sc_flags is None else sc_flags
    prec = np.full((n, nb), 0.01, np.float32) if prec is None else prec
    bin_flags = np.where(irr > 0, 0, 255).astype(np.uint8) if bin_flags is None else bin_flags
    meta = fits.BinTableHDU.from_columns([fits.Column("WAVELENGTH", f"{nb}E", array=lam[None, :].astype(np.float32)),
                                          fits.Column("ACCURACY", f"{nb}E", array=np.full((1, nb), 0.1, np.float32))], name="SpectrumMeta")
    units = fits.BinTableHDU.from_columns([fits.Column("TAI", "A40", array=np.array(["Seconds"]))], name="SpectrumUnits")
    cols = [fits.Column("TAI", "D", array=tai), fits.Column("YYYYDOY", "J", array=yyyydoy), fits.Column("SOD", "D", array=sod),
            fits.Column("FLAGS", "B", array=flags), fits.Column("SC_FLAGS", "B", array=sc_flags), fits.Column("INT_TIME", "E", array=np.full(n, 60.0)),
            fits.Column("IRRADIANCE", f"{nb}E", array=irr.astype(np.float32)), fits.Column("COUNT_RATE", f"{nb}E", array=np.zeros((n, nb), np.float32)),
            fits.Column("PRECISION", f"{nb}E", array=prec), fits.Column("BIN_FLAGS", f"{nb}B", array=bin_flags)]
    fits.HDUList([fits.PrimaryHDU(), meta, units, fits.BinTableHDU.from_columns(cols, name="Spectrum")]).writeto(path, overwrite=True)
