#!/usr/bin/env python3
"""D7b: write the frozen C7 line list from the C0 census (run in ~/d7b)."""
import numpy as np, time
out = ["# D7b C7 line list (D7b_PREREG sealed ad196a83), frozen BEFORE G1, written " + time.strftime("%Y-%m-%d %H:%M %Z"),
       "# from step C0 (d7b_census.py sha d2fa15f9; census/census_A.npz, census/census_B.npz): f = n + m/365.25 c/d, n = 1..360, |m| <= M",
       "# notch half-width 2/span of the segment; D7 existing notches (n c/d, n/0.99727 c/d) are kept in addition",
       "# columns: segment n m f_cpd"]
for seg in ("A", "B"):
    z = np.load(f"census/census_{seg}.npz", allow_pickle=True); M = int(z["M"]); Mr = int(z["Mraw"]); L = z["lines"]; span = float(z["span"])
    na = sum(l[2] == "already" for l in L); ns = sum(l[2] == "assigned" for l in L); un = [l for l in L if l[2] == "unassigned"]
    out.append(f"# segment {seg}: census lines {len(L)} (already {na}, assigned {ns}, unassigned {len(un)}); max |m| {Mr} -> M = {M}; span {span:.3f} d")
    for l in un: out.append(f"# segment {seg} UNASSIGNED (reported, not notched): f {float(l[0]):.5f} c/d, median relative power {float(l[1]):.1f}")
    for n in range(1, 361):
        for m in range(-M, M + 1): out.append(f"{seg} {n} {m} {n + m / 365.25:.8f}")
open("d7b_c7_lines.txt", "w").write("\n".join(out) + "\n")
