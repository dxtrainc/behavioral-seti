"""D12 targets (D12_PREREG.txt TARGETS): Gaia DR3, parallax > 50 mas, parallax_over_error > 10, 0.75 <= BP-RP <= 1.80,
4.0 <= M_G <= 7.5; positions propagated from epoch 2016.0 to 2013.0. Frozen before any IceCube data are read."""
import numpy as np, json
from astroquery.gaia import Gaia
Q = """SELECT source_id, ra, dec, pmra, pmdec, parallax, parallax_over_error, phot_g_mean_mag, bp_rp
FROM gaiadr3.gaia_source WHERE parallax > 50 AND parallax_over_error > 10 AND bp_rp BETWEEN 0.75 AND 1.80
AND phot_g_mean_mag + 5*LOG10(parallax) - 10 BETWEEN 4.0 AND 7.5"""
r = Gaia.launch_job_async(Q).get_results()
ra, dec = np.array(r["ra"], float), np.array(r["dec"], float); pmra = np.nan_to_num(np.array(r["pmra"], float)); pmd = np.nan_to_num(np.array(r["pmdec"], float))
dt = 2013.0 - 2016.0; dec13 = dec + pmd * dt / 3.6e6; ra13 = ra + pmra * dt / 3.6e6 / np.cos(np.radians(dec))
MG = np.array(r["phot_g_mean_mag"], float) + 5 * np.log10(np.array(r["parallax"], float)) - 10
out = dict(query=Q, n=len(r), source_id=[int(x) for x in r["source_id"]], ra2013=ra13.tolist(), dec2013=dec13.tolist(),
           parallax=[float(x) for x in r["parallax"]], bp_rp=[float(x) for x in r["bp_rp"]], MG=MG.tolist())
json.dump(out, open("d12_targets.json", "w"), indent=0)
print(f"targets: {len(r)} stars; distance {1000 / np.max(r['parallax']):.2f}-{1000 / np.min(r['parallax']):.1f} pc; dec {dec13.min():.1f}..{dec13.max():.1f}; north (dec > -5) {int((dec13 > -5).sum())}")
