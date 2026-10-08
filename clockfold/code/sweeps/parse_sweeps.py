#!/usr/bin/env python3
"""Sensitivity curves (SENS_CURVES_PREREG.txt): smallest injected amplitude recovered in EVERY trial, per search and period,
parsed from ~/sweeps/*.txt."""
import re, os, glob, collections
D = os.path.expanduser("~/sweeps"); curves = collections.OrderedDict()
def add(name, per_h, eps, hit, n):
    curves.setdefault(name, {}).setdefault(round(per_h, 2), []).append((eps, hit, n))
for f in sorted(glob.glob(f"{D}/*.txt")):
    base = os.path.basename(f)[:-4]
    for line in open(f, errors="replace"):
        if "SWEEP" not in line: continue
        m = re.search(r"SWEEP injection eps ([\d.e+-]+) of disc brightness at carr k=(\d+) \(([\d.]+) h\): recovered (\d+)/(\d+)", line)
        if m: add(base, float(m[3]), float(m[1]), int(m[4]), int(m[5])); continue
        m = re.search(r"SWEEP k=(\d+) \(([\d.]+) h\) eps ([\d.e+-]+) .*recovered in (\d+)/(\d+)", line)
        if m: add(base, float(m[2]), float(m[3]), int(m[4]), int(m[5])); continue
        m = re.search(r"SWEEP injection eps ([\d.e+-]+) at carr k=(\d+) \(([\d.]+) h\): recovered (.*)", line)
        if m:
            for fq, h, n in re.findall(r"(\d+):(\d+)/(\d+)", m[4]): add(f"{base} {fq} MHz", float(m[3]), float(m[1]), int(h), int(n))
            continue
        m = re.search(r"SWEEP injection (\S+)\s+carr\s+k=(\d+) \((\d+) min\) amplitude ([\d.e+-]+): recovered (\d+)/(\d+)", line)
        if m: add(f"{base} {m[1]}", float(m[3]) / 60, float(m[4]), int(m[5]), int(m[6])); continue
        m = re.search(r"SWEEP injection carr k=(\d+) \(period ([\d.]+) min\): ([\d.e+-]+) m/s -> recovered (\d+)/(\d+)", line)
        if m: add(base, float(m[2]) / 60, float(m[3]), int(m[4]), int(m[5])); continue
        m = re.search(r"SWEEP injection: ([\d.e+-]+) ppm square wave in raw GREEN at carr k=(\d+) \((\d+) min\), on G-R: recovered (\d+)/(\d+)", line)
        if m: add(base, float(m[3]) / 60, float(m[1]), int(m[4]), int(m[5])); continue
UNITS = {"aia_disc16": "fraction of disc", "hmi_disc16": "fraction of disc |B|", "hmi_disc2014": "fraction of disc |B|",
         "hmi_cells2014": "fraction of a cell", "golf_vel": "m/s", "colour": "ppm in green (G-R)"}
for name, d in curves.items():
    unit = next((u for k, u in UNITS.items() if name.startswith(k)), "fraction of flux" if name.startswith(("norp", "rstn")) else "native units")
    row = []
    for per in sorted(d):
        full = sorted(e for e, h, n in d[per] if h == n); mx = max(e for e, h, n in d[per])
        row.append(f"{per:g} h: {full[0]:.0e}" if full else f"{per:g} h: >{mx:.0e}")
    print(f"{name:26s} [{unit}]  " + " | ".join(row))
