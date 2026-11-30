"""Final D13 data accounting (clock-free): every catalogue L1 file is in exactly one class."""
import glob, csv, re, numpy as np, collections
import sys; B = sys.argv[1] if len(sys.argv) > 1 else "/tiles/neid"
cat = [r["l1filename"] for r in csv.DictReader(open(f"{B}/catalog_solarl1.csv"))]
good, snr_ok, failed = set(), set(), set()
for p in glob.glob(f"{B}/meas/*/*.npz"):
    z = np.load(p); g = np.isfinite(z["bjd"]) & (np.isfinite(z["v"]).mean(1) >= 0.5)
    for f, gg, s in zip(z["files"], g, z["snr50"]):
        f = str(f)
        if gg: good.add(f); (snr_ok.add(f) if s >= 150 else None)
        else: failed.add(f)
dark = {l.split()[0] for l in open(f"{B}/dark.log") if l.strip()}
miss = set(re.findall(r"neidL1_\d{8}T\d{6}\.fits", open(f"{B}/missing.log").read()))
c = collections.Counter()
for f in cat:
    c["measured" if f in good else "dark/no-wave/bad-cal" if f in dark else "archive unavailable" if f in miss else "measure failed" if f in failed else "UNACCOUNTED"] += 1
print(f"catalogue {len(cat)}:", dict(c)); print(f"measured with EXTSNR >= 150 (registered selection): {len(snr_ok)}")
ua = [f for f in cat if f not in good | dark | miss | failed]; print("unaccounted examples:", ua[:5])
