import re, collections, sys
for fn, pat, unit in (("pmode_cells.txt", r"SWEEP pmode k=(\d+) \(bit ([\d.]+) min\) eps ([\d.e-]+) .*recovered in (\d+)/12", "min"),
                      ("aia_cells10.txt", r"SWEEP k=(\d+) \(([\d.]+) h\) eps ([\d.e-]+) .*recovered in (\d+)/12", "h"),
                      ("aia_cells2p5.txt", r"SWEEP k=(\d+) \(([\d.]+) h\) eps ([\d.e-]+) .*recovered in (\d+)/12", "h")):
    try: lines = open(fn).read().splitlines()
    except FileNotFoundError: continue
    d = collections.defaultdict(dict)
    for l in lines:
        m = re.search(pat, l)
        if m: d[(int(m[1]), float(m[2]))][float(m[3])] = int(m[4])
    row = []
    for (k, per), v in sorted(d.items(), key=lambda x: -x[0][1] if unit == "h" else x[0][1]):
        full = [e for e, h in v.items() if h == 12]
        row.append(f"{per:g} {unit}: " + (f"{min(full):.0e}" if full else f">{max(v):.0e}"))
    print(fn, " | ".join(row))
