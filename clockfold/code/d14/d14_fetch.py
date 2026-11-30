#!/usr/bin/env python3
"""D14 data: STIX L1 ql-lightcurve, ql-background, ql-flareflag daily files from SOAR (4 parallel requests; resumable)."""
import os, csv, io, time, urllib.request, urllib.parse
from multiprocessing import Pool
B = os.path.expanduser("~/d14/data"); TAP = "https://soar.esac.esa.int/soar-sl-tap/tap/sync"
def listing(desc):
    q = (f"SELECT data_item_id, filename FROM soar.v_sc_data_item WHERE instrument='STIX' AND level='L1' AND is_active='true' "
         f"AND descriptor='{desc}' ORDER BY begin_time")
    u = TAP + "?" + urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC=100000, QUERY=q))
    return [(r["data_item_id"], r["filename"]) for r in csv.DictReader(io.StringIO(urllib.request.urlopen(u, timeout=600).read().decode()))]
def get(a):
    did, fn, sub = a; p = f"{B}/{sub}/{fn}"
    if os.path.exists(p) and os.path.getsize(p) > 0: return 0
    for k in range(4):
        try:
            urllib.request.urlretrieve(f"https://soar.esac.esa.int/soar-sl-tap/data?retrieval_type=LAST_PRODUCT&data_item_id={did}&product_type=SCIENCE", p + ".part")
            os.replace(p + ".part", p); return 1
        except Exception: time.sleep(10 * (k + 1))
    return -1
if __name__ == "__main__":
    jobs = []
    for desc in ("stix-ql-lightcurve", "stix-ql-background", "stix-ql-flareflag"):
        os.makedirs(f"{B}/{desc}", exist_ok=True); L = listing(desc); jobs += [(d, f, desc) for d, f in L]; print(desc, len(L), flush=True)
    with Pool(4) as p: r = p.map(get, jobs, chunksize=4)
    print(f"fetched {r.count(1)}, present {r.count(0)}, failed {r.count(-1)}", flush=True)
