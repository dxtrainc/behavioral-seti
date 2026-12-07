#!/usr/bin/env python3
"""D18 supporting-columns download D2 (clock-free): radial-velocity error, spurious-signal
flags, non-single-star and eclipsing-binary membership for the same stars and cells as d18_fetch.py.
Original header: D18 catalogue download (clock-free; no group statistic). Gaia DR4 vari_rotation_modulation joined to gaia_source,
parallax > PLX_MIN mas, in HEALPix (source_id) cells. Single stream, polite, resumable, adaptive cell splitting.
Each chunk: cat/c_L<level>_<cell>.csv.gz + .json (query text, expected count, rows, sha256).
Usage: d18_fetch.py [level=3]   (run under nohup; log to stdout)."""
import sys, os, time, json, gzip, hashlib, urllib.request, urllib.parse

TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
PLX_MIN = 2.0
OUT = os.path.expanduser("~/d18/cat2")
PAUSE = 1.5
MAXROWS = 12000      # split a cell expected to return more than this
TIMEOUT = 240
COLS = ("r.source_id, g.radial_velocity_error, g.phot_variable_flag, s.phot_g_corr_exf, s.phot_g_corr_ipd, "
        "s.phot_g_scanangle_sig24, s.phot_g_freq, n.number_of_pairs, e.source_id AS eb_source_id")
HEAD = "source_id,radial_velocity_error,phot_variable_flag,phot_g_corr_exf,phot_g_corr_ipd,phot_g_scanangle_sig24,phot_g_freq,number_of_pairs,eb_source_id"


def rng(level, cell):
    w = (1 << 35) * 4 ** (12 - level)
    return cell * w, (cell + 1) * w


def where(level, cell):
    a, b = rng(level, cell)
    return (f"FROM gaiadr4.vari_rotation_modulation AS r JOIN gaiadr4.gaia_source AS g ON g.source_id = r.source_id "
            f"LEFT JOIN gaiadr4.spurious_signal AS s ON s.source_id = r.source_id "
            f"LEFT JOIN gaiadr4.nss_multiplicity AS n ON n.source_id = r.source_id "
            f"LEFT JOIN gaiadr4.vari_eclipsing_binary AS e ON e.source_id = r.source_id "
            f"WHERE r.source_id >= {a} AND r.source_id < {b} AND g.source_id >= {a} AND g.source_id < {b} "
            f"AND g.parallax > {PLX_MIN}")


def tap(query):
    data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query}).encode()
    req = urllib.request.Request(TAP, data=data, headers={"User-Agent": "python-urllib-catalog-fetch"})
    with urllib.request.urlopen(req, timeout=TIMEOUT) as f:
        return f.read()


def tap_retry(query, tries=5):
    for i in range(tries):
        try:
            out = tap(query)
            time.sleep(PAUSE)
            return out
        except Exception as e:
            print(f"   retry {i + 1}: {type(e).__name__} {str(e)[:120]}", flush=True)
            time.sleep(20 * (i + 1))
    return None


def do_cell(level, cell):
    name = f"d_L{level}_{cell}"
    meta = os.path.join(OUT, name + ".json")
    if os.path.exists(meta):
        return
    if os.path.exists(os.path.join(OUT, name + ".split")):
        for c in range(4):
            do_cell(level + 1, cell * 4 + c)
        return
    w = where(level, cell)
    out = tap_retry("SELECT COUNT(*) " + w)
    n = None
    if out:
        try:
            n = int(out.decode().split()[1])
        except Exception:
            n = None
    if n is None or (n > MAXROWS and level < 9):
        print(f"{name}: count {n} -> split", flush=True)
        open(os.path.join(OUT, name + ".split"), "w").write(str(n))
        for c in range(4):
            do_cell(level + 1, cell * 4 + c)
        return
    q = f"SELECT {COLS} {w}"
    body = tap_retry(q) if n > 0 else (HEAD + "\n").encode()
    rows = (body.count(b"\n") - 1) if body else -1
    if body is None or rows != n or not body.startswith(b"source_id"):
        if level < 9:
            print(f"{name}: rows {rows} != count {n} -> split", flush=True)
            open(os.path.join(OUT, name + ".split"), "w").write(f"{n} {rows}")
            for c in range(4):
                do_cell(level + 1, cell * 4 + c)
        else:
            print(f"{name}: FAILED rows {rows} count {n}", flush=True)
        return
    tmp = os.path.join(OUT, name + ".csv.gz.tmp")
    with gzip.open(tmp, "wb", compresslevel=6) as f:
        f.write(body)
    os.replace(tmp, os.path.join(OUT, name + ".csv.gz"))
    json.dump({"cell": name, "query": q, "count": n, "rows": rows, "sha256_csv": hashlib.sha256(body).hexdigest(),
               "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}, open(meta + ".tmp", "w"))
    os.replace(meta + ".tmp", meta)
    print(f"{name}: {n} rows {len(body) / 1e6:.1f} MB", flush=True)


if __name__ == "__main__":
    level = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    cells = [int(x) for x in sys.argv[2:]] or range(12 * 4 ** level)
    os.makedirs(OUT, exist_ok=True)
    t0 = time.time()
    for c in cells:
        do_cell(level, c)
    print(f"ALL CELLS DONE in {(time.time() - t0) / 3600:.2f} h", flush=True)
