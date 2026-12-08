# D20 download (clock-free: extraction only, no statistic). For every bulk Gaia DR4 epoch-photometry file: read the Parquet
# footer and the source_id column by HTTP range requests; if a row group holds stars of the D18 pass A/B samples, fetch only
# the column chunks needed (G time/flux/error, BP and RP flux/error, flags) into a sparse local copy, keep the transits of
# those stars, write parts/<file>.parquet and delete the copy. Resumable: a file with a part is skipped.
# Usage: d20_fetch_all.py <threads> [file-list]     (default list: ext/_data_file_sizes.txt)
import nopandas
import sys, os, time, struct, urllib.request, numpy as np, pyarrow as pa, pyarrow.parquet as pq, pyarrow.compute as pc
from concurrent.futures import ThreadPoolExecutor
H = os.path.expanduser("~/d20/"); TMP = "/dev/shm/d20tmp/"; PARTS = H + "parts/"
os.makedirs(TMP, exist_ok=True); os.makedirs(PARTS, exist_ok=True)
BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/"
UA = {"User-Agent": "python-urllib-catalog-fetch"}
want = np.unique(np.concatenate([np.load(os.path.expanduser("~/d18/prep/%s/prep.npz" % t), allow_pickle=True)["sid"].astype(np.int64) for t in "AB"]))
WANT = pa.array(want)
COLS = ["source_id", "g_n_obs", "g_obs_time", "g_flux", "g_flux_error", "bp_flux", "bp_flux_error", "rp_flux", "rp_flux_error",
        "transit_acq_flags", "transit_proc_flags"]
T0 = time.time(); NB = [0]


def rng(url, a, b, fh):
    for att in range(6):
        try:
            r = urllib.request.urlopen(urllib.request.Request(url, headers=dict(UA, Range="bytes=%d-%d" % (a, b))), timeout=120)
            if r.status != 206:
                raise IOError("status %d" % r.status)
            fh.seek(a); n = 0
            while True:
                d = r.read(1 << 20)
                if not d:
                    break
                fh.write(d); n += len(d)
            if n != b - a + 1:
                raise IOError("short read %d of %d" % (n, b - a + 1))
            NB[0] += n; return
        except Exception as e:
            err = e; time.sleep(5 + 10 * att)
    raise IOError("range failed %s %d-%d: %s" % (url, a, b, err))


def chunks(md, g, names):
    rg = md.row_group(g); out = []
    for c in range(rg.num_columns):
        col = rg.column(c)
        if col.path_in_schema in names:
            a = col.data_page_offset
            if col.has_dictionary_page and col.dictionary_page_offset:
                a = min(a, col.dictionary_page_offset)
            out.append([a, a + col.total_compressed_size - 1])
    out.sort(); m = [out[0]]
    for a, b in out[1:]:
        if a <= m[-1][1] + 65536:
            m[-1][1] = max(m[-1][1], b)
        else:
            m.append([a, b])
    return m


def one(item):
    path, size = item; name = os.path.basename(path); part = PARTS + name
    if os.path.exists(part):
        return name, "skip"
    f = TMP + name; url = BASE + path
    try:
        with open(f, "wb") as fh:
            fh.truncate(size)
            tail = min(size, 262144); rng(url, size - tail, size - 1, fh); fh.flush()
            with open(f, "rb") as q:
                q.seek(size - 8); flen = struct.unpack("<I", q.read(4))[0]
            if flen + 8 > tail:
                rng(url, size - flen - 8, size - tail - 1, fh)
            fh.flush(); md = pq.ParquetFile(f).metadata
            for g in range(md.num_row_groups):
                for a, b in chunks(md, g, ("source_id",)):
                    rng(url, a, b, fh)
            fh.flush(); pf = pq.ParquetFile(f); keep = []; rows = 0
            for g in range(md.num_row_groups):
                s = pf.read_row_group(g, columns=["source_id"])["source_id"]; rows += len(s)
                if pc.any(pc.is_in(s, value_set=WANT)).as_py():
                    keep.append(g)
            for g in keep:
                for a, b in chunks(md, g, set(COLS) - {"source_id"}):
                    rng(url, a, b, fh)
            fh.flush()
        tabs = []
        if keep:
            pf = pq.ParquetFile(f)
            for g in keep:
                t = pf.read_row_group(g, columns=COLS); tabs.append(t.filter(pc.is_in(t["source_id"], value_set=WANT)))
            T = pa.concat_tables(tabs)
        else:
            T = pq.ParquetFile(f).schema_arrow.empty_table().select(COLS)
        pq.write_table(T, part + ".tmp"); os.replace(part + ".tmp", part); os.remove(f)
        return name, "rows %d groups %d/%d kept %d stars %d" % (rows, len(keep), md.num_row_groups, T.num_rows, len(pc.unique(T["source_id"])))
    except Exception as e:
        try:
            os.remove(f)
        except OSError:
            pass
        return name, "FAILED %s" % e


items = [(ln.split()[0][2:], int(ln.split()[1])) for ln in open(sys.argv[2] if len(sys.argv) > 2 else H + "ext/_data_file_sizes.txt")]
print("files", len(items), "| wanted stars", len(want), flush=True)
nf = 0; nd = 0
with ThreadPoolExecutor(int(sys.argv[1])) as ex:
    for i, (name, msg) in enumerate(ex.map(one, items)):
        nf += msg.startswith("FAILED"); nd += msg != "skip"
        if msg != "skip" and (nd % 50 == 0 or msg.startswith("FAILED") or nd < 20):
            print("%d/%d %s %s | %.0f MB/s %.1f h elapsed" % (i + 1, len(items), name, msg, NB[0] / 1e6 / (time.time() - T0), (time.time() - T0) / 3600), flush=True)
print("PASS OVER FILE LIST DONE | fetched %d | failed %d | parts present %d of %d | GB read %.1f" % (nd - nf, nf, len([x for x in os.listdir(PARTS) if x.endswith(".parquet")]), len(items), NB[0] / 1e9), flush=True)
if nf == 0 and len([x for x in os.listdir(PARTS) if x.endswith(".parquet")]) == len(items):
    print("ALL FILES DONE", flush=True)
