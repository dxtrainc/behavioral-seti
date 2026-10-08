import re, collections
d = collections.defaultdict(dict)
for l in open("/home/dxtra/sweeps/eovsa_partR.txt"):
    m = re.search(r"k=\s*(\d+) \(([\d.]+) h\)\s+([\d.]+) ps: (.*)", l)
    if not m: continue
    for n, h in re.findall(r"([\d.]+|all):(\d)/3", m[4]): d[(n, float(m[2]))][float(m[3])] = int(h)
for n in ["2.98", "5.51", "9.49", "15.50", "all"]:
    row = []
    for P in sorted({p for (nn, p) in d if nn == n}):
        e = sorted(a for a, h in d[(n, P)].items() if h == 3); row.append(f"{P}h:{e[0] if e else '>30'}")
    print(n, "GHz ps:", " ".join(row))
c = collections.defaultdict(dict)
for l in open("/home/dxtra/sweeps/dop_cells2014.txt"):
    m = re.search(r"SWEEP k=(\d+) \(([\d.]+) h\) eps ([\d.]+) m/s: recovered in (\d+)/12", l)
    if m: c[float(m[2])][float(m[3])] = int(m[4])
print("Doppler cells m/s:", " ".join(f"{P}h:{min([e for e, h in c[P].items() if h == 12], default='>100')}" for P in sorted(c)))
for l in open("/home/dxtra/sweeps/dop_cells2014.txt"):
    if "wrong clocks" in l or "threshold" in l: print(l.strip()[:160])
