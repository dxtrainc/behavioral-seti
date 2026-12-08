# clock-free probe: Parquet footer of bulk epoch-photometry files via HTTP range requests
import urllib.request, io, sys, time, pyarrow.parquet as pq
UA = {"User-Agent": "python-urllib-catalog-fetch"}
class HF(io.RawIOBase):
    def __init__(s, url):
        s.url = url; s.pos = 0; s.n = 0
        r = urllib.request.urlopen(urllib.request.Request(url, headers=UA, method="HEAD"), timeout=60); s.size = int(r.headers["Content-Length"])
    def seekable(s): return True
    def readable(s): return True
    def tell(s): return s.pos
    def seek(s, o, w=0):
        s.pos = o if w == 0 else (s.pos + o if w == 1 else s.size + o); return s.pos
    def read(s, n=-1):
        if n < 0: n = s.size - s.pos
        if n == 0: return b""
        r = urllib.request.urlopen(urllib.request.Request(s.url, headers=dict(UA, Range="bytes=%d-%d" % (s.pos, s.pos + n - 1))), timeout=120)
        b = r.read(); s.pos += len(b); s.n += len(b); return b
    def readinto(s, b):
        d = s.read(len(b)); b[:len(d)] = d; return len(d)
for path in sys.argv[1:]:
    t0 = time.time(); f = HF("https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/" + path)
    m = pq.ParquetFile(f).metadata
    print(path, "| size %d MB | rows %d | row groups %d | cols %d | footer bytes read %d | %.1f s" % (f.size // 1048576, m.num_rows, m.num_row_groups, m.num_columns, f.n, time.time() - t0))
    if path == sys.argv[1]:
        print("  columns:", [m.schema.column(i).path for i in range(m.num_columns)])
    for g in range(min(m.num_row_groups, 4)):
        rg = m.row_group(g)
        for c in range(rg.num_columns):
            col = rg.column(c)
            if col.path_in_schema in ("source_id",) and col.statistics is not None:
                print("  rg %d rows %d bytes %d source_id %d .. %d (healpix5 %d .. %d)" % (g, rg.num_rows, rg.total_byte_size, col.statistics.min, col.statistics.max, col.statistics.min >> 49, col.statistics.max >> 49))
