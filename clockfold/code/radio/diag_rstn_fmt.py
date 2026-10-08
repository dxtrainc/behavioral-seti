import gzip, glob, collections, random
random.seed(1)
L = collections.Counter(); P = collections.Counter(); F = collections.Counter(); nd = collections.Counter()
for s in ("learmonth", "palehua", "sagamore-hill", "san-vito"):
    files = sorted(glob.glob(f"rstn/{s}/*/*.gz"))
    for f in random.sample(files, 25):
        y = int(f.split("/")[2])
        with gzip.open(f, "rt", errors="replace") as h: lines = h.read().splitlines()
        if "|" in "".join(lines[:5]):                          # old format
            body = [l for l in lines if l[:4].isalpha() and l[4:5] == " " and "|" in l]
            for l in body[::500]:
                tok = l.split("|", 1)[1].split()
                F.update(tok[1::2]); nd[len(tok)] += 1
            P[("old", s, y // 10 * 10)] += 1
        else:
            body = [l for l in lines if l[:4].isalpha() and l[4:8].isdigit()]
            for l in body[::200]: L[(len(l.rstrip("\r")), s)] += 1
            P[("new", s, y // 10 * 10)] += 1
print("format by site/decade:", sorted(P.items()))
print("new-format line lengths (len, site): count:", sorted(L.items()))
print("old-format flag tokens:", F.most_common(12))
print("old-format tokens per line:", dict(nd))
