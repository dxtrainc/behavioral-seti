import os, glob, numpy as np, roman_datamodels as rdm, warnings, collections; warnings.filterwarnings("ignore")
H = os.path.expanduser("~/roman/"); rec = sorted(glob.glob(H + "recal/*_nojump_cal.asdf"))
def flat(d, pre=""):
    out = {}
    for k, v in d.items():
        if hasattr(v, "items"): out.update(flat(v, pre + k + "."))
        else: out[pre + k] = str(v)
    return out
tot = collections.Counter(); diffs = collections.defaultdict(set); soft = collections.defaultdict(set); first = True
for r in rec:
    a = H + "cal/" + os.path.basename(r).replace("_nojump_cal", "_cal"); A = rdm.open(a); R = rdm.open(r)
    for lab, M in (("archive", A), ("mine", R)):
        me = M.meta
        for k in ("calibration_software_name", "calibration_software_version", "sdf_software_version", "prd_version", "file_date"):
            v = str(me.get(k, "?")) if k != "file_date" else str(me.get(k, "?"))[:10]; soft[(lab, k)].add(v)
    ra = flat(A.meta.ref_file); rr = flat(R.meta.ref_file)
    for k in sorted(set(ra) | set(rr)):
        tot[k] += 1
        if ra.get(k) != rr.get(k): diffs[k].add((ra.get(k), rr.get(k)))
    ca = flat(A.meta.cal_step); cr = flat(R.meta.cal_step)
    if first:
        print("cal steps (archive | mine):"); [print("   %-22s %-12s %s" % (k, ca.get(k), cr.get(k))) for k in sorted(set(ca) | set(cr))]
        print("reference files of the first file (archive | mine):"); [print("   %-34s %-48s %s" % (k, ra.get(k), rr.get(k))) for k in sorted(set(ra) | set(rr))]
        da = np.array(A.data, dtype=np.float64); dr = np.array(R.data, dtype=np.float64); dq = np.array(A.dq); ok = np.isfinite(da) & np.isfinite(dr) & ((dq & 7) == 0) & (da > 5)
        print("pixels with no flag in the archive file: ratio mine/archive median %.5f, robust scatter %.5f (n %d)" % (np.median(dr[ok] / da[ok]), 1.4826 * np.median(np.abs(dr[ok] / da[ok] - np.median(dr[ok] / da[ok]))), ok.sum()))
        print("photometry conversion archive %s | mine %s" % (A.meta.photometry.conversion_megajanskys, R.meta.photometry.conversion_megajanskys))
        first = False
print("\nfiles compared:", len(rec))
for k, v in sorted(soft.items()): print("  ", k[1], "|", k[0], "|", sorted(v))
print("reference-file entries that differ between archive and mine, over all files:")
for k, v in sorted(diffs.items()): print("   %-34s %d distinct pairs, e.g. %s" % (k, len(v), sorted(v, key=str)[:2]))
print("entries identical in every file:", sorted(k for k in tot if k not in diffs))
