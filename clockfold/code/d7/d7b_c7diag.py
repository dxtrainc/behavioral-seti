#!/usr/bin/env python3
"""D7b synthetic diagnostic: for a few keys, every wrong-clock COUNTED test with p < 1e-10 (with the engine's notches incl. C7),
its frequency and its offset from the nearest n + m/365.25 (|m| <= 30). Usage: d7b_c7diag.py PREP KEYS K0 K1 [engine args...]"""
import sys, os, numpy as np
PREP, KEYS, K0, K1 = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); extra = sys.argv[5:]
here = os.path.dirname(os.path.abspath(__file__)); sys.argv = ["d7_fold2.py", PREP, KEYS, "/tmp/d7b_unused"] + extra
src = open(f"{here}/d7_fold2.py").read(); exec(src[:src.index("\nt0 = time.time()\n")])
hits = []
for q0 in range(K0, K1, 64):
  S = despread(Wall[q0:min(K1, q0 + 64)])
  for c in CLK:
    for j in range(1, len(SC)):
        g = GEOM[(c, j)]; P = fold_p(S, g); P = P.get() if not CPU else P; cnt = g["cnt"]
        for kk, ii in zip(*np.nonzero((P < 1e-10) & cnt[None, :])): hits.append((float(g["f"][ii]), float(P[kk, ii]), c, j, q0 + int(kk)))
  del S
print(f"wrong-clock counted tests p<1e-10 over keys {K0}-{K1 - 1}: {len(hits)}; keys involved {sorted(set(h[4] for h in hits))[:30]}; distinct wrong clocks {len(set((h[2], h[3]) for h in hits))}")
u, n = np.unique(np.round([h[0] for h in hits], 2), return_counts=True); print("by frequency (c/d, count):", list(zip(u[np.argsort(-n)][:15], np.sort(n)[::-1][:15])))
fs = np.array([h[0] for h in hits])
for f, p, c, j, k in sorted(hits, key=lambda h: h[1])[:25]:
    best = min(((abs(f - (round(f - m / 365.25) + m / 365.25)), round(f - m / 365.25), m) for m in range(-30, 31)))
    print(f"  f {f:10.5f} c/d  p {p:.1e}  {c:5s} wrong {j:2d} key {k}  nearest n+m/yr: n {best[1]} m {best[2]:+d} off {best[0] / (1 / SPAN):.2f} res")
