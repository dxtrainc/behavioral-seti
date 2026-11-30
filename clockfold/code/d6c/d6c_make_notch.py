#!/usr/bin/env python3
"""D6c C6 (D6c_PREREG.txt): the frozen daily-sideband line list f_hnm = h + n f_syn + m/365.25, h 1..4, n -24..24, m -2..2,
f_syn = 1/27.2753 c/d. Writes d6c_notch.txt (one frequency per line, c/d, 10 decimals, sorted)."""
import numpy as np
FS = 1 / 27.2753
L = sorted(h + n * FS + m / 365.25 for h in range(1, 5) for n in range(-24, 25) for m in range(-2, 3))
open("d6c_notch.txt", "w").write("".join(f"{x:.10f}\n" for x in L)); print(len(L), "lines written")
