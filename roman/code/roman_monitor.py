#!/usr/bin/env python3
# Monthly check for new public Roman Space Telescope data in the MAST archive (asked for by the operator 2026-12-12).
# Compares the archive with the state saved by the previous run and writes REPORT_<date>.txt beside this file.
# E-mails only if ROMAN_MONITOR_MAILTO is set in the environment, and then only when something is new or the check failed.
# Anonymous, read-only, a few small queries; nothing is downloaded.
# Usage: roman_monitor.py [--no-mail]
import json, os, sys, re, time, hashlib, datetime, urllib.request, urllib.parse, smtplib, collections
from email.message import EmailMessage
HERE = os.path.dirname(os.path.abspath(__file__)); STATE = os.path.join(HERE, "state.json")
UA = {"User-Agent": "python-urllib-catalog-fetch"}
COLS = "obs_id,proposal_id,target_name,dataproduct_type,calib_level,filters,t_min,t_obs_release,instrument_name"
ROMAN = {"paramName": "obs_collection", "values": ["ROMAN"]}
KNOWN = ["r0105401002001001003_0001_wfi01_f146"]          # more are added from ~/roman/field_files.txt below
PAGE = "https://archive.stsci.edu/missions-and-data/roman"
API = "https://mast.stsci.edu/search/roman/api/v0.1/"
MJD0 = datetime.date(1858, 11, 17)
def mjd(d): return (d - MJD0).days
def day(m): return (MJD0 + datetime.timedelta(days=int(m))).isoformat()

def caom(filters, columns=COLS, timeout=600):
    req = {"service": "Mast.Caom.Filtered", "format": "json", "params": {"columns": columns, "filters": filters}}
    body = urllib.parse.urlencode({"request": json.dumps(req)}).encode()
    r = urllib.request.Request("https://mast.stsci.edu/api/v0/invoke", data=body, headers=dict(UA, **{"Content-type": "application/x-www-form-urlencoded"}))
    err = None
    for attempt in range(3):
        try:
            j = json.loads(urllib.request.urlopen(r, timeout=timeout).read())
            if j.get("status") != "COMPLETE": raise RuntimeError("status %s %s" % (j.get("status"), str(j.get("msg"))[:200]))
            return j.get("data", [])
        except Exception as e:
            err = e; time.sleep(20)
    raise RuntimeError("archive query failed 3 times: %r" % (err,))

def get(url, timeout=120):
    return urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout).read()

def tally(rows):
    c = collections.Counter((str(r.get("proposal_id")), str(r.get("target_name")), str(r.get("dataproduct_type")), str(r.get("calib_level")), str(r.get("filters"))) for r in rows)
    return ["   %7d  programme %s | target %s | %s | level %s | filter %s" % ((n,) + k) for k, n in c.most_common(40)] + (["   ... %d more combinations" % (len(c) - 40)] if len(c) > 40 else [])

def main():
    mail = "--no-mail" not in sys.argv
    today = datetime.date.today(); now = mjd(today)
    first = not os.path.exists(STATE)
    # 61377 = 2026-12-03: the listing ended at observations of 2026-12-02 when last looked at (2026-12-08 = 61382)
    st = json.load(open(STATE)) if not first else {"last_run_mjd": 61382, "max_t_min": 61377.0, "high_level_ids": None, "other_type_ids": None, "known": {}, "page_hash": None}
    out = ["ROMAN ARCHIVE CHECK %s (previous check %s)" % (today.isoformat(), "none, this run sets the baseline" if first else day(st["last_run_mjd"]))]
    new, errs = [], []

    # 1. observations taken after the newest one seen so far, one query per 5 days
    try:
        rows = []; a = int(st["max_t_min"])
        while a <= now:
            rows += [r for r in caom([ROMAN, {"paramName": "t_min", "values": [{"min": a, "max": a + 5}]}]) if r.get("t_min") and r["t_min"] > st["max_t_min"]]
            a += 5
        seen = {}
        for r in rows: seen.setdefault(r["obs_id"], r)
        rows = list(seen.values())
        out.append("\n1. Observations taken after %s (MJD %.3f): %d" % (day(st["max_t_min"]), st["max_t_min"], len(rows)))
        if rows:
            mx = max(r["t_min"] for r in rows); out += tally(rows); out.append("   newest now %s" % day(mx))
            new.append("%d observations taken after %s (newest %s)" % (len(rows), day(st["max_t_min"]), day(mx))); st["max_t_min"] = mx
    except Exception as e: errs.append("1 new observations: %r" % (e,))

    # 2. older observations released since the previous check
    try:
        rows = caom([ROMAN, {"paramName": "t_obs_release", "values": [{"min": st["last_run_mjd"], "max": now + 1}]}])
        out.append("\n2. Observations with a release date since the previous check: %d" % len(rows))
        if rows: out += tally(rows); new.append("%d observations released since %s" % (len(rows), day(st["last_run_mjd"])))
    except Exception as e: errs.append("2 newly released: %r" % (e,))

    # 3. combined products (levels 3 and 4) and 4. anything that is not an image or spectrum (light curves, catalogues)
    for n, key, label, flt in [(3, "high_level_ids", "Level 3 and 4 products (mosaics, catalogues)", {"paramName": "calib_level", "values": [3, 4]}),
                               (4, "other_type_ids", "Products that are not images or spectra (time series, catalogues, cubes)", {"paramName": "dataproduct_type", "values": ["timeseries", "catalog", "cube", "measurements", "sed"]})]:
        try:
            rows = caom([ROMAN, flt]); ids = sorted(set(str(r["obs_id"]) for r in rows)); old = st.get(key)
            add = [] if old is None else [r for r in rows if str(r["obs_id"]) not in set(old)]
            nadd = len(set(str(r["obs_id"]) for r in add))
            out.append("\n%d. %s: %d listed%s" % (n, label, len(ids), "" if old is None else ", %d not seen before" % nadd))
            if old is None: out += tally(rows)
            elif add: out += tally(add); new.append("%d new entries: %s" % (nadd, label.lower()))
            st[key] = ids
        except Exception as e: errs.append("%d %s: %r" % (n, label, e))

    # 5. have the exposures we measured been reprocessed? (pipeline version, reference context, set of files)
    try:
        ff = os.path.expanduser("~/roman/field_files.txt")
        if os.path.exists(ff):
            names = [l.split()[0].replace("_cal.asdf", "") for l in open(ff) if l.strip()]
            for k in (names[0], names[len(names) // 2], names[-1]):
                if k not in KNOWN: KNOWN.append(k)
        out.append("\n5. Archive processing of %d exposures measured on 2026-12-08" % len(KNOWN))
        for d in KNOWN:
            p = json.loads(get(API + "list_products?dataset_ids=" + d)).get("products", [])
            sig = sorted("%s|%s|%s|%s" % (x.get("file_suffix"), x.get("calibration_software_version"), x.get("crds_context_used"), x.get("size")) for x in p)
            vers = sorted(set(x.get("calibration_software_version") or "?" for x in p))
            old = st["known"].get(d)
            ch = old is not None and old != sig
            out.append("   %s: %d files, pipeline version %s%s" % (d, len(p), ", ".join(vers), "  CHANGED (files, sizes or versions differ from the previous check)" if ch else ""))
            if ch: new.append("archive files of %s changed (reprocessed?), pipeline version now %s" % (d, ", ".join(vers)))
            if not p: errs.append("5: no products listed for %s" % d)
            else: st["known"][d] = sig
    except Exception as e: errs.append("5 reprocessing: %r" % (e,))

    # 6. the archive's Roman page (announcements of releases); numbers and markup stripped so that counters do not trigger it
    try:
        h = get(PAGE).decode("utf-8", "replace")
        h = re.sub(r"(?is)<(script|style|noscript).*?</\1>", " ", h); t = re.sub(r"(?s)<[^>]+>", " ", h); t = re.sub(r"\s+", " ", re.sub(r"\d+", "", t)).strip()
        hs = hashlib.sha256(t.encode()).hexdigest(); ch = st["page_hash"] not in (None, hs)
        out.append("\n6. Archive's Roman page %s: text %s" % (PAGE, "CHANGED since the previous check, worth reading" if ch else "unchanged" if st["page_hash"] else "recorded"))
        if ch:
            new.append("the archive's Roman page text changed: " + PAGE)
            old = set(st.get("page_sentences", [])); out += ["   + " + s[:300] for s in re.split(r"(?<=[.!?]) ", t) if s not in old and len(s) > 25][:15]
        st["page_hash"] = hs; st["page_sentences"] = re.split(r"(?<=[.!?]) ", t)
    except Exception as e: errs.append("6 page: %r" % (e,))

    out.append("\nRESULT: " + ("NEW: " + "; ".join(new) if new else "baseline recorded; nothing is compared on the first run" if first else "nothing new"))
    if errs: out.append("CHECKS THAT FAILED (not counted as 'nothing new'): " + " || ".join(errs))
    if not errs: st["last_run_mjd"] = now          # a failed check keeps the old date so that nothing is skipped next month
    rep = os.path.join(HERE, "REPORT_%s.txt" % today.isoformat()); txt = "\n".join(out) + "\n"
    open(rep, "w").write(txt); json.dump(st, open(STATE + ".tmp", "w")); os.replace(STATE + ".tmp", STATE)
    with open(os.path.expanduser("~/TEST_QUEUE.txt"), "a") as f:
        f.write("%s ROMAN monthly archive check: %s%s (%s)\n" % (datetime.datetime.now().strftime("%Y-%m-%d %H:%M"), "NEW: " + "; ".join(new) if new else "nothing new", " | FAILED CHECKS: %d" % len(errs) if errs else "", rep))
    print(txt)
    to = os.environ.get("ROMAN_MONITOR_MAILTO", "").strip()      # set by the operator in the crontab; no address is kept in this file
    if mail and to and (new or errs):
        m = EmailMessage(); m["From"] = os.environ.get("ROMAN_MONITOR_MAILFROM", "reminder@localhost"); m["To"] = to
        m["Subject"] = "Roman archive check: " + ("new data listed" if new else "the check failed")
        m.set_content(txt + "\nMonthly check set up on 2026-12-12 (zeus ~/roman/monitor/roman_monitor.py, cron on the 1st). Nothing was downloaded.\n")
        with smtplib.SMTP(os.environ.get("ROMAN_MONITOR_SMTP", "localhost"), 25, timeout=30) as s: s.send_message(m)
if __name__ == "__main__": main()
