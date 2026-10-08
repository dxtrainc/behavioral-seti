#!/usr/bin/env python3
"""Minimal JSOC export client over the HTTP API (the drms package is unusable on zeus: pandas/numpy ABI clash).
Submits an as-is FITS export for a record set, polls until JSOC has staged it, then downloads the files in parallel.
Usage: jsoc_export.py 'RECORDSET' OUTDIR [THREADS]
The address is the registered export address (set JSOC_EMAIL to your JSOC-registered address)."""
import json, os, sys, time, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor
BASE = "http://jsoc.stanford.edu"; NOTIFY = os.environ["JSOC_EMAIL"]   # your JSOC-registered export address
ds, out = sys.argv[1], sys.argv[2]; nthr = int(sys.argv[3]) if len(sys.argv) > 3 else 4
os.makedirs(out, exist_ok=True)
def get(url, tries=5):
    for k in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as r: return r.read()
        except Exception as e:
            err = e; time.sleep(10 * (k + 1))
    raise err
q = urllib.parse.urlencode({"op": "exp_request", "ds": ds, "notify": NOTIFY, "method": "url", "protocol": "fits",
                            "format": "json", "process": "n=0|no_op", "requestor": "none", "filenamefmt": "{seriesname}.{T_REC:A}.{WAVELNTH}.{segment}"})
r = json.loads(get(f"{BASE}/cgi-bin/ajax/jsoc_fetch?{q}"))
print("request:", {k: r.get(k) for k in ("status", "requestid", "count", "size", "error")}, flush=True)
rid = r.get("requestid")
if not rid: sys.exit(1)
t0 = time.time()
while True:
    s = json.loads(get(f"{BASE}/cgi-bin/ajax/jsoc_fetch?op=exp_status&requestid={rid}&format=json"))
    st = int(s.get("status", -1))
    if st == 0: break
    if st not in (1, 2, 6):
        print("export failed:", s, flush=True); sys.exit(1)
    time.sleep(20)
files = s["data"]; d = s["dir"]
print(f"staged {len(files)} files, {s.get('size')} MB, after {time.time()-t0:.0f} s", flush=True)
def dl(f):
    dst = os.path.join(out, f["filename"])
    if os.path.exists(dst): return 0
    b = get(f"{BASE}{d}/{f['filename']}"); open(dst + ".part", "wb").write(b); os.replace(dst + ".part", dst); return len(b)
t1 = time.time()
with ThreadPoolExecutor(nthr) as ex: n = sum(ex.map(dl, files))
print(f"downloaded {n/1e9:.2f} GB in {time.time()-t1:.0f} s ({n/1e6/max(time.time()-t1,1):.1f} MB/s)  DONE", flush=True)
