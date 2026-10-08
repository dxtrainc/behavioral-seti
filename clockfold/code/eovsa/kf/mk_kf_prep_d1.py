#!/usr/bin/env python3
"""Build ~/eovsa/kf/kf_prep_d1.py from kf_prep.py: D1 Amendment 4 - the KF_DRY p-mode null shifts GOLF by -1000.3 d (as D1
Amendment 2 did for Part P) instead of +1000.3 d. Nothing else changes (the registered/injection path never uses the shift)."""
import os
B = os.path.expanduser("~/eovsa/kf"); s = open(f"{B}/kf_prep.py").read()
old = "t + 1000.3"; assert s.count(old) == 4, s.count(old); s = s.replace(old, "t + DSHIFT")
a = 'AD, CH, KEYS, OUT = sys.argv[1:5]; DRY = os.environ.get("KF_DRY") == "1"; INJ = os.environ.get("KF_INJ")'
assert s.count(a) == 1
s = s.replace(a, a + "\nDSHIFT = -1000.3                         # D1 Amendment 4: dry p-mode null shifted BACKWARDS, inside GOLF (was +1000.3)")
s = s.replace('"""Clock-free preparation', '"""[D1 Amendment 4 copy: KF_DRY GOLF shift -1000.3 d] Clock-free preparation', 1)
open(f"{B}/kf_prep_d1.py", "w").write(s); print("built kf_prep_d1.py")
