#!/usr/bin/env python3
"""D7 data, SLOW incremental fetch from LASP (user 2026-11-11: run a one-day pace test). One request at a time, a FIXED gap of
GAP s between request starts (never shortened). On 429: honour Retry-After if given, else wait 15 min doubling to 2 h, then
resume at the same gap. Resumable (skips day dirs already holding >= 2 non-empty files). Stops after HOURS. Log ~/d7/slow.log;
tally ~/d7/slow_tally.txt. Usage: d7_slow.py GAP_S HOURS"""
import os, re, sys, time, urllib.request, urllib.error, datetime as dt
GAP, HOURS = float(sys.argv[1]), float(sys.argv[2]); T_END = time.time() + HOURS * 3600
B = "https://lasp.colorado.edu/eve/data_access/eve_data/products/level2b"; OUT = os.path.expanduser("~/d7/data")
UA = {"User-Agent": "dxtra-research/1.0 (solar EUV study, slow paced; contact rtg via dxtra.com)"}
st = {"req": 0, "ok": 0, "r429": 0, "err": 0, "bytes": 0, "files": 0}; last = [0.0]
def log(m):
    with open(os.path.expanduser("~/d7/slow.log"), "a") as f: f.write(time.strftime("%F %T ") + m + "\n")
def tally(final=False):
    with open(os.path.expanduser("~/d7/slow_tally.txt"), "w") as f:
        f.write(f"{time.strftime('%F %T')} gap {GAP:.0f} s; requests {st['req']}, ok {st['ok']}, 429 {st['r429']}, other errors {st['err']}, "
                f"files {st['files']}, {st['bytes']/1e6:.1f} MB{'  FINAL' if final else ''}\n")
class Stop(Exception): pass
def get(url, path=None):
    back = 900
    while True:
        if time.time() > T_END: raise Stop
        w = GAP - (time.time() - last[0])
        if w > 0: time.sleep(w)
        last[0] = time.time(); st["req"] += 1
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=600) as r: data = r.read()
            st["ok"] += 1; st["bytes"] += len(data)
            if path:
                with open(path + ".part", "wb") as f: f.write(data)
                os.replace(path + ".part", path); st["files"] += 1
            tally(); return data
        except urllib.error.HTTPError as e:
            if e.code == 404: st["ok"] += 1; return None
            if e.code == 429:
                st["r429"] += 1; ra = e.headers.get("Retry-After"); wait = int(ra) if ra and ra.isdigit() else back
                log(f"429 on {url}; Retry-After {ra!r}; waiting {wait} s (after {st['ok']} ok)"); tally(); time.sleep(wait); back = min(back * 2, 7200); continue
            st["err"] += 1; log(f"HTTP {e.code} on {url}; waiting {back} s"); time.sleep(back); back = min(back * 2, 7200)
        except Exception as e:
            st["err"] += 1; log(f"error {e!r} on {url}; waiting {back} s"); time.sleep(back); back = min(back * 2, 7200)
log(f"START slow fetch: gap {GAP} s, {HOURS} h")
d = dt.date(2010, 4, 30); end = dt.date.today()
try:
    while d <= end:
        y, doy = d.year, d.timetuple().tm_yday; sub = f"{OUT}/{y}/{doy:03d}"
        have = os.path.isdir(sub) and sum(1 for f in os.listdir(sub) if f.endswith(".fit.gz") and os.path.getsize(f"{sub}/{f}") > 0) >= 2
        if not have:
            html = get(f"{B}/{y}/{doy:03d}/")
            if html:
                os.makedirs(sub, exist_ok=True)
                for nm in sorted(set(re.findall(rb'(EV[SL]_L2B_\d{7}_\d{3}_\d{2}\.fit\.gz)', html))):
                    p = f"{sub}/{nm.decode()}"
                    if not (os.path.exists(p) and os.path.getsize(p) > 0): get(f"{B}/{y}/{doy:03d}/{nm.decode()}", p)
            log(f"{d} done")
        d += dt.timedelta(days=1)
    log("ALL DONE")
except Stop: log("time limit reached")
tally(final=True); log("STOP " + open(os.path.expanduser("~/d7/slow_tally.txt")).read().strip())
