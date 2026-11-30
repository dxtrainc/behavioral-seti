#!/usr/bin/env python3
"""D7 data, DIRECT-NAME paced fetch (2026-11-17): every file so far is EV?_L2B_YYYYDDD_008_01.fit.gz, so each day first requests
the two predicted names directly (2 requests/day instead of listing + 2); if either is absent (404), the day falls back to the
directory listing (catches EVL-only days and any later version/revision). Otherwise as below.
D7 data, PARALLEL paced fetch from LASP (user 2026-11-13: 3 simultaneous downloads, each once a minute, if 1/min works).
Worker W of NW takes the days with ordinal % NW == W. Each worker: one request at a time, fixed GAP s between its request starts.
On 429 from ANY worker: it writes ~/d7/pause_until (epoch) = now + Retry-After or 15 min doubling to 2 h; every worker checks that
file before each request and sleeps until it has passed, so all back off together. Resumable (skips day dirs with >= 2 non-empty
files, or a .listed marker written once every file in that day's listing is present - e.g. EVL-only days). Logs to ~/d7/slow.log with a worker tag; tally ~/d7/par_tally_wW.txt. Usage: d7_par.py W NW GAP_S HOURS"""
import os, re, sys, time, urllib.request, urllib.error, datetime as dt
W, NW, GAP, HOURS = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]); T_END = time.time() + HOURS * 3600
B = "https://lasp.colorado.edu/eve/data_access/eve_data/products/level2b"; D7 = os.path.expanduser("~/d7"); OUT = f"{D7}/data"; PAUSE = f"{D7}/pause_until"
UA = {"User-Agent": "dxtra-research/1.0 (solar EUV study, paced; contact rtg via dxtra.com)"}
st = {"req": 0, "ok": 0, "r429": 0, "err": 0, "bytes": 0, "files": 0}; last = [0.0]; back = [900]
def log(m):
    with open(f"{D7}/slow.log", "a") as f: f.write(time.strftime("%F %T ") + f"[w{W}] " + m + "\n")
def tally(final=False):
    with open(f"{D7}/par_tally_w{W}.txt", "w") as f:
        f.write(f"{time.strftime('%F %T')} w{W}/{NW} gap {GAP:.0f} s; requests {st['req']}, ok {st['ok']}, 429 {st['r429']}, other errors {st['err']}, files {st['files']}, {st['bytes']/1e6:.1f} MB{'  FINAL' if final else ''}\n")
class Stop(Exception): pass
def wait_pause():
    try: until = float(open(PAUSE).read())
    except Exception: return
    if until > time.time(): time.sleep(until - time.time())
def get(url, path=None):
    while True:
        if time.time() > T_END: raise Stop
        wait_pause(); w = GAP - (time.time() - last[0])
        if w > 0: time.sleep(w)
        wait_pause(); last[0] = time.time(); st["req"] += 1
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=600) as r: data = r.read()
            st["ok"] += 1; st["bytes"] += len(data); back[0] = 900
            if path:
                with open(path + ".part", "wb") as f: f.write(data)
                os.replace(path + ".part", path); st["files"] += 1
            tally(); return data
        except urllib.error.HTTPError as e:
            if e.code == 404: st["ok"] += 1; return None
            st["r429" if e.code == 429 else "err"] += 1; ra = e.headers.get("Retry-After"); wt = int(ra) if ra and ra.isdigit() else back[0]
            if e.code == 429:
                with open(PAUSE, "w") as f: f.write(str(time.time() + wt))
            log(f"HTTP {e.code} on {url}; Retry-After {ra!r}; all workers pause {wt} s (after {st['ok']} ok)"); tally(); time.sleep(wt); back[0] = min(back[0] * 2, 7200)
        except Exception as e:
            st["err"] += 1; log(f"error {e!r} on {url}; waiting {back[0]} s"); time.sleep(back[0]); back[0] = min(back[0] * 2, 7200)
log(f"START parallel worker {W}/{NW}: gap {GAP} s, {HOURS} h"); time.sleep(W * GAP / NW)      # stagger the workers
d = dt.date(2010, 4, 30); end = dt.date.today()
try:
    while d <= end:
        if d.toordinal() % NW == W:
            y, doy = d.year, d.timetuple().tm_yday; sub = f"{OUT}/{y}/{doy:03d}"
            have = os.path.exists(f"{sub}/.listed") or (os.path.isdir(sub) and sum(1 for f in os.listdir(sub) if f.endswith(".fit.gz") and os.path.getsize(f"{sub}/{f}") > 0) >= 2)
            if not have:
                os.makedirs(sub, exist_ok=True); ok2 = True
                for kind in ("EVS", "EVL"):                                          # direct names first
                    nm = f"{kind}_L2B_{y}{doy:03d}_008_01.fit.gz"; pth = f"{sub}/{nm}"
                    if os.path.exists(pth) and os.path.getsize(pth) > 0: continue
                    if get(f"{B}/{y}/{doy:03d}/{nm}", pth) is None: ok2 = False
                if ok2:
                    open(f"{sub}/.listed", "w").close(); log(f"{d} done (direct)"); d += dt.timedelta(days=1); continue
                html = get(f"{B}/{y}/{doy:03d}/")                                    # fallback: the listing
                if html:
                    os.makedirs(sub, exist_ok=True)
                    for nm in sorted(set(re.findall(rb'(EV[SL]_L2B_\d{7}_\d{3}_\d{2}\.fit\.gz)', html))):
                        p = f"{sub}/{nm.decode()}"
                        if not (os.path.exists(p) and os.path.getsize(p) > 0): get(f"{B}/{y}/{doy:03d}/{nm.decode()}", p)
                if html: open(f"{sub}/.listed", "w").close()         # every file the listing names is present: never re-list this day
                log(f"{d} done")
        d += dt.timedelta(days=1)
    log("ALL DONE (this worker)")
except Stop: log("time limit reached")
tally(final=True)
