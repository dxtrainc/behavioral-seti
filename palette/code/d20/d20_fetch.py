# D20 feasibility (clock-free in the D18 sense: no group statistic). Downloads the bulk epoch-photometry files of the
# chosen regions, keeps the transits of D18 pass-B gold stars only, deletes each file after extraction.
import nopandas
import sys, numpy as np, os, subprocess, pyarrow as pa, pyarrow.parquet as pq, pyarrow.compute as pc, time
from concurrent.futures import ThreadPoolExecutor
H = os.path.expanduser("~/d20/"); TMP = H + "tmp/"; os.makedirs(TMP, exist_ok=True)
p = np.load(os.path.expanduser("~/d18/prep/B/prep.npz"), allow_pickle=True); gold = pa.array(p["sid"].astype(np.int64))
COLS = ["source_id", "transit_id", "g_n_obs", "g_obs_time", "g_flux", "g_flux_error", "bp_obs_time", "bp_flux", "bp_flux_error",
        "rp_obs_time", "rp_flux", "rp_flux_error", "transit_acq_flags", "transit_proc_flags"]
def one(path):
    f = TMP + os.path.basename(path)
    for a in range(4):
        r = subprocess.run(["curl", "-s", "-f", "-m", "900", "-A", "python-urllib-catalog-fetch", "-o", f,
                            "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/" + path])
        if r.returncode == 0: break
        time.sleep(10)
    else:
        return path, None
    t = pq.read_table(f, columns=COLS); n = t.num_rows
    t = t.filter(pc.is_in(t["source_id"], value_set=gold)); os.remove(f)
    print("%s rows %d kept %d stars %d" % (os.path.basename(path), n, t.num_rows, len(pc.unique(t["source_id"]))), flush=True)
    return path, t
with ThreadPoolExecutor(6) as ex:
    res = list(ex.map(one, open(H + "files.txt").read().split()))
bad = [a for a, t in res if t is None]; print("FAILED files:", bad)
T = pa.concat_tables([t for _, t in res if t is not None])
pq.write_table(T, H + "epochs_gold.parquet")
print("DONE transits", T.num_rows, "stars", len(pc.unique(T["source_id"])), "failed", len(bad))
