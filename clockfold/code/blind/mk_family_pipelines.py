"""Build *_family.py copies of the four blind-round pipelines: identical, plus a listing of every masked true test below
the threshold with its odd multiples (3k, 5k, 7k) and the MASKED_CANDIDATE_PREREG Amendment 1 flag. Built BEFORE round 2."""
import os, re
H = os.path.expanduser("~")
def patch(src, dst, anchor, add):
    s = open(src).read(); assert s.count(anchor) == 1, (src, anchor)
    ind = re.search(r"\n([ ]*)" + re.escape(anchor.strip()), s).group(1)
    block = "\n".join(ind + l if l.strip() else l for l in add.strip("\n").split("\n"))
    s = s.replace(anchor, anchor + "\n" + block)
    s = s.replace('"""[ERRATUM RERUN copy', '"""[BLIND ROUND 2 FAMILY copy: + masked-test listing, MASKED_CANDIDATE_PREREG Amendment 1] [ERRATUM RERUN copy', 1)
    open(dst, "w").write(s); print("wrote", dst)
RADIO = '''
Pk = dict(zip([int(x) for x in ks], [float(x) for x in p]))
odd = [(m, Pk[m * int(k)]) for m in (3, 5, 7) if m * int(k) in Pk and not daynotch(np.array([m * f]))[0]]
fam = any(x < 1e-4 for _, x in odd)
print("  MASKED TEST %s %s k=%d (%.3f h) p %.1e, masking line %.1e; odd: %s%s" % (FREQS[q], c, int(k), 24 / f, pp, lmin, ", ".join("%dk %.1e" % (m, x) for m, x in odd) or "none in range", "  -> FAMILY CANDIDATE" if fam else ""), flush=True)'''
patch(f"{H}/radio/fold_radio_aud.py", f"{H}/blind/fold_radio_family.py", "                nmask += 1; lmin = LPv[near].min()", RADIO)
patch(f"{H}/radio/fold_harps_aud.py", f"{H}/blind/fold_harps_family.py", "                nmask += 1; lmin = LPv[near].min()", RADIO)
DISC = '''
Pk = {int(kk): float(pv) for kk, pv, ff in allres[c][0]}
odd = [(m, Pk[m * int(k)]) for m in (3, 5, 7) if m * int(k) in Pk and not orbital(m * f)]
fam = any(x < 1e-4 for _, x in odd)
print("  MASKED TEST %s k=%d (%.3f h) p %.1e, masking line %.1e; odd: %s%s" % (c, int(k), 24 / f, p, lmin, ", ".join("%dk %.1e" % (m, x) for m, x in odd) or "none in range", "  -> FAMILY CANDIDATE" if fam else ""), flush=True)'''
patch(f"{H}/sdo/fold_disc16_orb_aud.py", f"{H}/blind/fold_disc16_family.py", "        nmask += 1; lmin = LPv[near].min()", DISC)
FINE = '''
odd = []
for m in (3, 5, 7):
    jj = np.flatnonzero(KS == m * int(KS[qq]))
    if len(jj) and not orbital(np.array([fkc[jj[0]]]))[0]: odd.append((m, float(tr[ci][jj[0]])))
fam = any(x < 1e-4 for _, x in odd)
print("  MASKED TEST cell %s %s k=%d (%.3f h) p %.1e, masking line %.1e; odd: %s%s" % (ij, c, int(KS[qq]), 24 / fkc[qq], tr[ci][qq], lmin, ", ".join("%dk %.1e" % (m, x) for m, x in odd) or "none in range", "  -> FAMILY CANDIDATE" if fam else ""), flush=True)'''
patch(f"{H}/sdo/fold_fine_aud.py", f"{H}/blind/fold_fine_family.py", "                nmask += 1; lmin = LPv[near].min()", FINE)
