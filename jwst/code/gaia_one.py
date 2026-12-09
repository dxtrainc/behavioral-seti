# Gaia DR4 epoch photometry of ONE star from the bulk Parquet files (range requests), and its D20 chromatic index.
# Usage: gaia_one.py <source_id> <label>
import sys; import os; sys.path.insert(0, os.path.expanduser("~/d20"))
import nopandas, os, struct, io, urllib.request, numpy as np, pyarrow.parquet as pq, pyarrow as pa
SID = int(sys.argv[1]); LAB = sys.argv[2]; BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/"; UA = {"User-Agent": "python-urllib-catalog-fetch"}
L = [l.split("\t") for l in open(os.path.expanduser("~/d20/ext/_data_file_sizes.txt")) if l.strip()]; L = [(p.strip().lstrip("./"), int(s)) for p, s in L if p.strip().endswith(".parquet")]
def get(url, a, b):
    return urllib.request.urlopen(urllib.request.Request(url, headers=dict(UA, Range="bytes=%d-%d" % (a, b))), timeout=120).read()
class RF(io.RawIOBase):
    def __init__(s, url, size): s.url, s.size, s.pos, s.cache = url, size, 0, {}
    def seekable(s): return True
    def readable(s): return True
    def tell(s): return s.pos
    def seek(s, o, w=0): s.pos = o if w == 0 else (s.pos + o if w == 1 else s.size + o); return s.pos
    def read(s, n=-1):
        if n < 0: n = s.size - s.pos
        if n == 0: return b""
        d = get(s.url, s.pos, min(s.pos + n, s.size) - 1); s.pos += len(d); return d
    def readinto(s, b): d = s.read(len(b)); b[:len(d)] = d; return len(d)
def meta(i):
    p, size = L[i]; f = pq.ParquetFile(io.BufferedReader(RF(BASE + p, size), buffer_size=1 << 18)); md = f.metadata; ci = [k for k in range(md.num_columns) if md.schema.column(k).name == "source_id"][0]
    st = [md.row_group(g).column(ci).statistics for g in range(md.num_row_groups)]; return f, [(s.min, s.max) for s in st]
lo, hi = 0, len(L) - 1; probes = 0; found = None
while lo <= hi:
    mid = (lo + hi) // 2; f, rg = meta(mid); probes += 1; a = min(r[0] for r in rg); b = max(r[1] for r in rg)
    print("probe", probes, mid, L[mid][0], a, b, flush=True)
    if SID < a: hi = mid - 1
    elif SID > b: lo = mid + 1
    else: found = (mid, f, rg); break
if found is None: print("NOT FOUND (files may not be ordered by source_id)"); sys.exit(1)
mid, f, rg = found; cols = ["source_id", "g_obs_time", "g_flux", "g_flux_error", "bp_flux", "bp_flux_error", "rp_flux", "rp_flux_error"]
rows = {c: [] for c in cols}
for g, (a, b) in enumerate(rg):
    if a <= SID <= b:
        t = f.read_row_group(g, columns=cols); s_ = t.column("source_id").to_numpy(); k = s_ == SID
        for c in cols[1:]:
            v = t.column(c).to_pylist()
            for i in np.where(k)[0]:
                x = v[int(i)]; rows[c] += list(x) if isinstance(x, (list, tuple)) else [x]
row = {c: np.array([np.nan if x is None else x for x in rows[c]], float) for c in cols[1:]}
if not len(row["g_flux"]): print("row not found"); sys.exit(1)
np.savez(os.path.expanduser("~/jwst/gaia_%s.npz" % LAB), **row)
A = row; mag = {b: -2.5 * np.log10(np.where(A[b + "_flux"] > 0, A[b + "_flux"], np.nan)) for b in ("g", "bp", "rp")}; err = {b: 1.0857 * A[b + "_flux_error"] / A[b + "_flux"] for b in ("g", "bp", "rp")}
g, bp, rp = mag["g"], mag["bp"], mag["rp"]; ok = np.isfinite(g) & np.isfinite(bp) & np.isfinite(rp)
for v in (g, bp, rp):
    med = np.nanmedian(v); md = 1.4826 * np.nanmedian(np.abs(v - med)); ok &= np.abs(v - med) < 5 * max(md, 1e-4)
def slope(x, y):
    x = x - x.mean(); y = y - y.mean(); sxx = (x * x).sum(); s = (x * y).sum() / sxx; r = y - s * x; return s, np.sqrt((r * r).sum() / (len(x) - 2) / sxx)
n = int(ok.sum()); eg = np.median(err["g"][ok]); vg = g[ok].var(ddof=1); att = max(1 - eg ** 2 / vg, 0.05)
c, ec = slope(g[ok], (bp - rp)[ok]); sB, eB = slope(g[ok], bp[ok]); sR, eR = slope(g[ok], rp[ok])
print("%s Gaia DR4 %d: transits %d, clean %d | G scatter %.4f mag (reported error %.4f) | chromatic index c = %.3f +- %.3f | BP slope %.3f +- %.3f | RP slope %.3f +- %.3f | attenuation %.3f" % (LAB, SID, len(g), n, g[ok].std(ddof=1), eg, c / att, ec / att, sB / att, eB / att, sR / att, eR / att, att))
