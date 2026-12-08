# clock-free: which bulk epoch-photometry regions hold the most D18 gold stars per file?
import numpy as np, os, re, collections
p = np.load(os.path.expanduser("~/d18/prep/B/prep.npz"), allow_pickle=True); sid = p["sid"].astype(np.uint64); b = p["b"]
files = collections.defaultdict(list)
for ln in open(os.path.expanduser("~/d20/ext/_data_file_sizes.txt")):
    path, sz = ln.split(); files[re.search(r"region=(\w+)", path).group(1)].append((path[2:], int(sz)))
lev = collections.Counter(len(r) - 1 for r in files); print("regions by level:", sorted(lev.items()))
D = "0123456789AB"
def code(s, n):
    base = int(s >> np.uint64(59)); c = D[base]
    for k in range(1, n + 1):
        c += str(int((s >> np.uint64(59 - 2 * k)) & np.uint64(3)))
    return c
cnt = collections.Counter(); miss = 0
for s in sid:
    for n in range(0, 8):
        c = code(s, n)
        if c in files: cnt[c] += 1; break
    else: miss += 1
print("gold stars", len(sid), "unassigned", miss)
rows = sorted(((cnt[r] / len(files[r]), r, cnt[r], len(files[r]), sum(z for _, z in files[r]) / 1e9) for r in files), reverse=True)
print("gold per file: best 12:", [(r, c, n, round(g, 1)) for q, r, c, n, g in rows[:12]])
q = np.array([x[0] for x in rows]); print("gold per file percentiles 10/50/90/99:", np.percentile(q, [10, 50, 90, 99]).round(1))
tot = 0; gb = 0; pick = []
for qq, r, c, n, g in rows:
    pick.append(r); tot += c; gb += g
    if tot >= 6000: break
print("regions picked", len(pick), "gold stars", tot, "GB", round(gb, 1), "files", sum(len(files[r]) for r in pick))
open(os.path.expanduser("~/d20/regions.txt"), "w").write("\n".join(pick))
open(os.path.expanduser("~/d20/files.txt"), "w").write("\n".join(f for r in pick for f, _ in files[r]))
