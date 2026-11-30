#!/usr/bin/env python3
"""D7 data, polite sequential fetch from LASP (its server returns 429 to recursive crawls): one request at a time, >= 3 s apart
(stretched x1.5 after every 429, up to 20 s), exponential backoff on 429/5xx (60 s doubling to 30 min). Per day: the directory listing, then the EVS and EVL L2B
files. Resumable (skips files present with non-zero size). Log ~/d7/fetch.log."""
import os, re, time, urllib.request, urllib.error, datetime as dt
B = "https://lasp.colorado.edu/eve/data_access/eve_data/products/level2b"; OUT = os.path.expanduser("~/d7/data"); GAP = [3.0]
last = [0.0]
def get(url, path=None):
    back = 60
    while True:
        w = GAP[0] - (time.time() - last[0])
        if w > 0: time.sleep(w)
        last[0] = time.time()
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "dxtra-research/1.0 (solar EUV study; contact via dxtra.com)"})
            with urllib.request.urlopen(req, timeout=300) as r: data = r.read()
            if path:
                with open(path + ".part", "wb") as f: f.write(data)
                os.replace(path + ".part", path)
            return data
        except urllib.error.HTTPError as e:
            if e.code == 404: return None
            if e.code in (429, 500, 502, 503, 504):
                if e.code == 429: GAP[0] = min(GAP[0] * 1.5, 20.0)                        # settle at the rate LASP tolerates
                log(f"HTTP {e.code} on {url}; sleeping {back} s; request gap now {GAP[0]:.1f} s"); time.sleep(back); back = min(back * 2, 1800); continue
            raise
        except Exception as e:
            log(f"error {e!r} on {url}; sleeping {back} s"); time.sleep(back); back = min(back * 2, 1800)
def log(m):
    with open(os.path.expanduser("~/d7/fetch.log"), "a") as f: f.write(time.strftime("%F %T ") + m + "\n")
d = dt.date(2010, 4, 30); end = dt.date.today(); n = 0; log("START polite sequential fetch")
while d <= end:
    y, doy = d.year, d.timetuple().tm_yday; sub = f"{OUT}/{y}/{doy:03d}"
    have = os.path.isdir(sub) and sum(1 for f in os.listdir(sub) if f.endswith(".fit.gz") and os.path.getsize(f"{sub}/{f}") > 0) >= 2
    if not have:
        html = get(f"{B}/{y}/{doy:03d}/")
        if html:
            names = sorted(set(re.findall(rb'(EV[SL]_L2B_\d{7}_\d{3}_\d{2}\.fit\.gz)', html)))
            os.makedirs(sub, exist_ok=True)
            for nm in names:
                nm = nm.decode(); p = f"{sub}/{nm}"
                if not (os.path.exists(p) and os.path.getsize(p) > 0): get(f"{B}/{y}/{doy:03d}/{nm}", p); n += 1
    if d.day == 1: log(f"{d}: {n} files fetched so far")
    d += dt.timedelta(days=1)
log(f"ALL DONE: {n} files fetched")
