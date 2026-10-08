import re, collections
R = collections.defaultdict(lambda: collections.defaultdict(list))
for l in open("/home/dxtra/sweeps/kf_sweep.log"):
    m = re.search(r"(T11 key (\d+)|T10) carr k=(\d+) eps ([\d.e-]+) seed \d: .*p\(XX, YY\) = ([\d.e+-]+) ([\d.e+-]+)", l)
    if not m: continue
    test = f"T11 key {m[2]}" if m[2] else "T10"; thr = 1.58e-9 if m[2] else 2.5e-6
    R[(test, int(m[3]))][float(m[4])].append(max(float(m[5]), float(m[6])) < thr)
for test in ["T11 key 1305", "T11 key 40", "T10"]:
    row = []
    for k in sorted(k for t, k in R if t == test):
        d = R[(test, k)]; ok = sorted(e for e, v in d.items() if len(v) == 2 and all(v))
        row.append(f"{24 / (k / 27.2753 * 0.99727 + 0) :.1f}h:" + (f"{ok[0]:.0e}" if ok else f">{max(d):.0e}"))
    print(test, " ".join(row))
