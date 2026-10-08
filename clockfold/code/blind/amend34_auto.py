#!/usr/bin/env python3
"""MASKED_CANDIDATE_PREREG Amendments 3 AND 4, applied automatically after a blind-round analysis (BLIND_TEST9_PREREG.txt):
as amend3_auto.py, plus the CELL implementation (Amendment 4; multi-year records only, B3 = HMI 2010-2025) via cell_peakdiag.py.
Reads the frozen pipelines' outputs in ROUND/analysis, takes every MASKED TEST (already below that search's final threshold)
that neither the 1e3 rule (MASKED CANDIDATE) nor the family rule (-> FAMILY CANDIDATE) reports, and runs the registered
peak-frequency diagnostic on the blinded file only: peakdiag_disc.py (B3 disc, B4), peakdiag_radio.py with fold_radio_aud
(B1) or fold_harps_aud (B2). Masked CELL tests (B3 cells) are listed as not covered (no cell implementation).
Usage: amend3_auto.py ~/blind/round5 [OUT]      -> ROUND/analysis/AMEND3.txt (or OUT)"""
import os, re, sys, subprocess
R = os.path.expanduser(sys.argv[1]); A = os.path.join(R, "analysis"); H = os.path.expanduser("~")
PY = [os.path.join(H, "opt/sunpyenv/bin/python"), "-W", "ignore"]
ENV = dict(os.environ, OMP_NUM_THREADS="4", OPENBLAS_NUM_THREADS="4")
out = open(sys.argv[2] if len(sys.argv) > 2 else os.path.join(A, "AMEND3.txt"), "w")
def say(s): print(s, flush=True); out.write(s + "\n"); out.flush()
def run(cmd, cwd, env=ENV):
    r = subprocess.run(["nice", "-n", "10"] + cmd, cwd=cwd, env=env, capture_output=True, text=True)
    return [l for l in (r.stdout + r.stderr).splitlines() if l.startswith("==") or "AMENDMENT 3" in l or "fine scan" in l
            or "masking line" in l or "Traceback" in l or "Error" in l]
def rescued(txt):
    """(label, clock, k) already reported by the 1e3 rule or the family rule"""
    s = set()
    for m in re.finditer(r"MASKED CANDIDATE\s+(\S+)\s+(\w+)\s+k=\s*(\d+)", txt): s.add((m[1], m[2], int(m[3])))
    for m in re.finditer(r"MASKED TEST (\S+) (\w+) k=(\d+) .*-> FAMILY CANDIDATE", txt): s.add((m[1], m[2], int(m[3])))
    for m in re.finditer(r"MASKED CANDIDATE (\w+)\s+k=\s*(\d+)", txt): s.add(("", m[1], int(m[2])))          # disc format
    for m in re.finditer(r"MASKED TEST (\w+) k=(\d+) .*-> FAMILY CANDIDATE", txt): s.add(("", m[1], int(m[2])))
    return s
say(f"AMENDMENT 3 (peak-frequency rule) applied to {R}")
# ---- B1 NoRP, B2 HARPS-N (one test per series)
for f, mod, key in (("B1_norp.txt", "fold_radio_aud", "B1"), ("B2_harps.txt", "fold_harps_aud", "B2")):
    txt = open(os.path.join(A, f)).read(); freqs = re.search(r"frequencies \[([^\]]*)\]", txt)[1].replace("'", "").split(", ")
    done = rescued(txt); n = 0
    for m in re.finditer(r"MASKED TEST (\S+) (\w+) k=(\d+) \(([\d.]+) h\) p ([\d.e+-]+)", txt):
        lab, c, k = m[1], m[2], int(m[3]); q = [float(x) for x in freqs].index(float(lab)); n += 1
        if any(d[1] == c and d[2] == k and (d[0] == '' or float(d[0]) == float(lab)) for d in done):
            say(f"{key} series {lab} {c} k={k}: already reported (1e3 or family rule)"); continue
        say(f"{key} series {lab} {c} k={k} ({m[4]} h, p {m[5]}):")
        for l in run(PY + [os.path.join(H, "blind/peakdiag_radio.py"), mod, os.path.join(R, key + ".npz"), str(q), c, str(k)], os.path.join(H, "radio")): say("  " + l)
    say(f"{key}: {n} masked tests examined")
# ---- B3 disc (HMI 2014, k <= 300), B4 AIA disc
for f, key, kmax in (("B3_disc.txt", "B3", "300"), ("B4_aia_disc.txt", "B4", "512")):
    txt = open(os.path.join(A, f)).read(); done = rescued(txt); items = []
    for m in re.finditer(r"MASKED TEST (\w+) k=(\d+) \(([\d.]+) h\) p ([\d.e+-]+)", txt):
        c, k = m[1], int(m[2])
        if any(d[1] == c and d[2] == k for d in done) or "FAMILY CANDIDATE" in txt[m.start():txt.find("\n", m.start())]:
            say(f"{key} disc {c} k={k}: already reported (1e3 or family rule)"); continue
        items.append(f"{c},{k}")
    say(f"{key} disc: {len(items)} masked tests for the peak rule: {items}")
    if items:
        env = dict(ENV, PEAKS=";".join(items), FOLD_KMAX=kmax)
        for l in run(PY + [os.path.join(H, "blind/peakdiag_disc.py"), os.path.join(R, key + ".npz")], os.path.join(H, "sdo"), env): say("  " + l)
# ---- B3 cells (HMI 2010-2025, multi-year): Amendment 4
txt = open(os.path.join(A, "B3_cells.txt")).read(); items = []
done = set()
for m in re.finditer(r"MASKED CANDIDATE cell lat\s*([+-]?[\d.]+) lon\s*([\d.]+) (\w+)\s+k=\s*(\d+)", txt):
    done.add((int(round((float(m[1]) + 55) / 10)), int(round((float(m[2]) - 5) / 10)), m[3], int(m[4])))
for m in re.finditer(r"MASKED TEST cell \((\d+), (\d+)\) (\w+) k=(\d+) \(([\d.]+) h\) p ([\d.e+-]+)[^\n]*", txt):
    i, j, c, k = int(m[1]), int(m[2]), m[3], int(m[4])
    if "FAMILY CANDIDATE" in m[0] or (i, j, c, k) in done: say(f"B3 cell ({i},{j}) {c} k={k}: already reported (1e3 or family rule)"); continue
    items.append(f"{i},{j},{c},{k}")
say(f"B3 cells: {len(items)} masked tests for the cell peak rule (Amendment 4): {items}")
if items:
    env = dict(ENV, FOLD_KMAX="300")
    for l in run(PY + [os.path.join(H, "blind/cell_peakdiag.py"), os.path.join(R, "B3.npz")] + items, os.path.join(H, "sdo"), env): say("  " + l)
say("AMEND3_DONE")
