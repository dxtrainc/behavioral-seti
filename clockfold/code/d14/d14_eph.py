"""D14: Solar Orbiter heliocentric positions from JPL Horizons (id -144), hourly, 2020-04-13 .. 2026-09-02, ecliptic J2000
(the D4 PSP format: jd_tdb, xyz_au_eclj2000_heliocentric). Queried in 6-month pieces; saved and hashed before use."""
import os, json, urllib.request, urllib.parse, numpy as np
out_t, out_x = [], []
starts = np.arange(np.datetime64("2020-04-13"), np.datetime64("2026-09-02"), np.timedelta64(182, "D"))
for s in starts:
    e = min(s + np.timedelta64(182, "D"), np.datetime64("2026-09-02"))
    q = dict(format="json", COMMAND="'-144'", EPHEM_TYPE="VECTORS", CENTER="'500@10'", START_TIME=f"'{s}'", STOP_TIME=f"'{e}'",
             STEP_SIZE="'1 h'", REF_PLANE="ECLIPTIC", REF_SYSTEM="J2000", VEC_TABLE="1", OUT_UNITS="AU-D", CSV_FORMAT="YES")
    r = json.load(urllib.request.urlopen("https://ssd.jpl.nasa.gov/api/horizons.api?" + urllib.parse.urlencode(q), timeout=300))["result"]
    body = r.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()
    for ln in body:
        p = [x.strip() for x in ln.split(",")]; out_t.append(float(p[0])); out_x.append([float(p[2]), float(p[3]), float(p[4])])
t = np.array(out_t); x = np.array(out_x); o = np.argsort(t); t, x = t[o], x[o]; u = np.unique(t, return_index=True)[1]
np.savez(os.path.expanduser("~/d14/eph_solo_horizons.npz"), jd_tdb=t[u], xyz_au_eclj2000_heliocentric=x[u])
print("rows", len(u), "r AU", np.linalg.norm(x[u], axis=1).min().round(3), np.linalg.norm(x[u], axis=1).max().round(3))
