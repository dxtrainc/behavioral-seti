"""D1 Amendment 2: ~/eovsa/eovsa_scale_d1.py = eovsa_scale_aud.py with the dry-run GOLF shift -1000.3 d and TSPLIT = 2019-07-28."""
import os
E = os.path.expanduser("~/eovsa"); s = open(f"{E}/eovsa_scale_aud.py").read()
a = 'DRY = 1000.3 if os.environ.get("DRYRUN") == "1" else 0.0'
b = 'DRY = -1000.3 if os.environ.get("DRYRUN") == "1" else 0.0                      # D1 Amendment 2: backwards, inside GOLF'
c = 'TSPLIT = float((np.datetime64("2019-05-16") - np.datetime64("2010-01-01")).astype(int))'
d = 'TSPLIT = float((np.datetime64("2019-07-28") - np.datetime64("2010-01-01")).astype(int))  # D1 Amendment 2: midpoint of the D1 span'
assert s.count(a) == 1 and s.count(c) == 1
s = s.replace(a, b).replace(c, d).replace('"""EOVSA scale-up folds', '"""[D1 copy, D1_PREREG Amendment 2: dry GOLF shift -1000.3 d, TSPLIT 2019-07-28] EOVSA scale-up folds', 1)
open(f"{E}/eovsa_scale_d1.py", "w").write(s); print("wrote eovsa_scale_d1.py")
