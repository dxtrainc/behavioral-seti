#!/usr/bin/env python3
"""Build ~/d4/fold_d4_sweep.py from ~/newch/fold_newch_sweep.py (same replacements as mk_fold_d4.py) (D4_PREREG.txt): the changes are where the clock phases come from and the
registered alpha (0.005 per spacecraft) -
the six rotation clocks are read from the series file (base_<clock>, spacecraft view) with each clock's mean rate measured
from its own phase, and the GOLF p-mode phase is evaluated at t + dt_pm (light time). Everything else is untouched."""
import os
s = open(os.path.expanduser("~/newch/fold_newch_sweep.py")).read()
def rep(a, b):
    global s; assert s.count(a) == 1, (s.count(a), a[:80]); s = s.replace(a, b)
rep("[SENSITIVITY SWEEP copy (fold_newch)", "[D4 SWEEP copy (D4_PREREG.txt): clocks from the series file - spacecraft view, light time; alpha 0.005] [SENSITIVITY SWEEP copy (fold_newch)")
rep("    L0 = L0_deg(T); frac = (-L0 / 360.0) % 1.0; phic = frac + np.round(T / 27.2753 - frac); BASE = CT.bases(T, phic - phic[0])",
    "    BASE = {c: Z[f\"base_{c}\"].astype(float) for c in RATE}                                   # D4: spacecraft-centric phases\n"
    "    for c in BASE: RATE[c] = (BASE[c][-1] - BASE[c][0]) / (T[-1] - T[0])                     # D4: measured mean rate")
rep("    inr = (T > tg[0]) & (T < tg[-1]); ig = np.clip(np.round((T - tg[0]) * 86400 / DTG).astype(np.int64), 0, len(tg) - 1)",
    "    TP = T + Z[\"dt_pm\"]                                                                        # D4: light-time-corrected GOLF time\n"
    "    inr = (TP > tg[0]) & (TP < tg[-1]); ig = np.clip(np.round((TP - tg[0]) * 86400 / DTG).astype(np.int64), 0, len(tg) - 1)")
rep("PMOK = inr & ~(gapm[ig] | gap1[ig] | gap2[ig]); PH = np.where(PMOK, np.interp(T, tg, phm), np.nan)",
    "PMOK = inr & ~(gapm[ig] | gap1[ig] | gap2[ig]); PH = np.where(PMOK, np.interp(TP, tg, phm), np.nan)")
rep("MINBIT, PMAXD, ALPHA, WIN = float(Z[\"minbit\"]), 3.5, 0.01, 27.0", "MINBIT, PMAXD, ALPHA, WIN = float(Z[\"minbit\"]), 3.5, 0.005, 27.0   # D4: alpha 0.005 per spacecraft (Bonferroni over two runs)")
open(os.path.expanduser("~/d4/fold_d4_sweep.py"), "w").write(s); print("built fold_d4_sweep.py")
