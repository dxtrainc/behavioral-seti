# builds d20_geom.py from the sealed D18 preparation code: identical, plus one sample cut S7 (apparent G < g_max)
import os
p = open(os.path.expanduser("~/d18/d18_prep.py")).read()
old = "S = c[\"S6\"]\n"; assert p.count(old) == 1
p = p.replace(old, "c[\"S7\"] = c[\"S6\"] & (A[\"g\"] < PAR[\"g_max\"])          # D20: apparent-magnitude limit\nS = c[\"S7\"]\n")
old = "out(\"CUT TABLE"; assert p.count(old) == 1
p = p.replace("D18 preparation (clock-free).", "D20 geometry = D18 preparation (clock-free) with the extra cut S7: G < g_max.").replace("D18 PREP", "D20 GEOM (D18 PREP + S7)")
open(os.path.expanduser("~/d20/d20_geom.py"), "w").write(p)
i = p.index("out(\"CUT TABLE"); print(p[i-300:i+200])
