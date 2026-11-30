#!/usr/bin/env python3
"""Build ~/d5/fold_d5.py from ~/d4/fold_d4.py (D5_PREREG.txt): the only changes are the tag and the registered alpha (0.01;
D5 is a single run). The p-mode stage drops itself because dt_pm is NaN (no GOLF overlap claimed)."""
import os
s = open(os.path.expanduser("~/d4/fold_d4.py")).read()
def rep(a, b):
    global s; assert s.count(a) == 1, (s.count(a), a[:80]); s = s.replace(a, b)
rep('"""[D4 copy (D4_PREREG.txt): clocks from the series file - spacecraft view, light time]', '"""[D5 copy (D5_PREREG.txt): Solar Orbiter EUI/FSI; alpha 0.01] [D4 copy (D4_PREREG.txt): clocks from the series file - spacecraft view, light time]')
rep('MINBIT, PMAXD, ALPHA, WIN = float(Z["minbit"]), 3.5, 0.005, 27.0   # D4: alpha 0.005 per spacecraft (Bonferroni over two runs)',
    'MINBIT, PMAXD, ALPHA, WIN = float(Z["minbit"]), 3.5, 0.01, 27.0    # D5: alpha 0.01 (single run)')
open(os.path.expanduser("~/d5/fold_d5.py"), "w").write(s); print("built fold_d5.py")
