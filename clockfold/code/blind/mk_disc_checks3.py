import sys
s = open("/home/dxtra/blind/fold_disc16_b4checks.py").read()
a = 'for cc, kk in (("carrS", 413), ("coreS", 438)):'
assert s.count(a) == 1
open("/home/dxtra/blind/fold_disc16_checks3_B4.py", "w").write(s.replace(a, 'for cc, kk in (("eqS", 103), ("eqS", 309), ("core", 122)):').replace('print("B4 ', 'print("B4 '))
open("/home/dxtra/blind/fold_disc16_checks3_B3.py", "w").write(s.replace(a, 'for cc, kk in (("eq", 19), ("eq", 57), ("eq", 247)):').replace('print("B4 ', 'print("B3disc '))
