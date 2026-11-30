#!/usr/bin/env python3
"""D5 streaming reduction (D5_PREREG.txt REDUCTION; clock-free). Lists EUI FSI L2 174/304 images per year from SOAR TAP,
downloads each, computes DISC (mean DN/s, r < 0.95 R_sun) and RING (mean DN/s, 1.05 < r < 1.50 R_sun) with validity
(>= 99% of the region's pixels finite and positive), keeps DATE-AVG, XPOSURE, CRLN_OBS, DSUN_OBS, HGLN_OBS, deletes the file.
Results per (descriptor, year, chunk) in ~/d5/red/. Resumable. Usage: d5_stream.py NWORKERS"""
import os, sys, csv, io, time, urllib.request, urllib.parse, numpy as np
from multiprocessing import Pool
from astropy.io import fits
B = os.path.expanduser("~/d5"); TAP = "https://soar.esac.esa.int/soar-sl-tap/tap/sync"
DESC = ["eui-fsi174-image", "eui-fsi304-image"]; CH = 200
def log(m):
    with open(f"{B}/stream.log", "a") as f: f.write(time.strftime("%F %T ") + m + "\n")
def listing(desc, year):
    q = (f"SELECT data_item_id, begin_time FROM soar.v_sc_data_item WHERE instrument='EUI' AND level='L2' AND is_active='true' "
         f"AND descriptor='{desc}' AND begin_time >= '{year}-01-01' AND begin_time < '{year + 1}-01-01' ORDER BY begin_time")
    u = TAP + "?" + urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC=2000000, QUERY=q))
    return [r["data_item_id"] for r in csv.DictReader(io.StringIO(urllib.request.urlopen(u, timeout=600).read().decode()))]
def reduce_one(path):
    h = fits.open(path); hdu = h[1] if h[0].data is None else h[0]; H = hdu.header; d = hdu.data.astype(np.float32)
    PC = np.array([[H.get("PC1_1", 1), H.get("PC1_2", 0)], [H.get("PC2_1", 0), H.get("PC2_2", 1)]])
    w = np.array([-H["CRVAL1"] / H["CDELT1"], -H["CRVAL2"] / H["CDELT2"]]); dp = np.linalg.solve(PC, w)
    cx, cy = H["CRPIX1"] - 1 + dp[0], H["CRPIX2"] - 1 + dp[1]; rs = H["RSUN_ARC"] / H["CDELT1"]
    yy, xx = np.ogrid[:d.shape[0], :d.shape[1]]; r = np.hypot(xx - cx, yy - cy) / rs
    out = []
    for lo, hi in ((0.0, 0.95), (1.05, 1.50)):
        m = (r >= lo) & (r < hi); v = d[m]; good = np.isfinite(v) & (v > 0)
        out += [float(np.mean(v[good])) if good.any() else np.nan, float(good.mean()) if v.size else 0.0, float(m.sum())]
    return [H.get("DATE-AVG", ""), H.get("XPOSURE", np.nan), H.get("CRLN_OBS", np.nan), H.get("DSUN_OBS", np.nan), H.get("HGLN_OBS", np.nan)] + out
def job(a):
    desc, year, k, ids = a; out = f"{B}/red/{desc}_{year}_{k:04d}.npz"
    if os.path.exists(out): return len(ids), 0
    rows, nf = [], 0
    for did in ids:
        p = f"{B}/tmp/{did}.fits"
        for attempt in range(3):
            try:
                urllib.request.urlretrieve(f"https://soar.esac.esa.int/soar-sl-tap/data?retrieval_type=LAST_PRODUCT&data_item_id={did}&product_type=SCIENCE", p)
                rows.append([did] + reduce_one(p)); break
            except Exception:
                time.sleep(5 * (attempt + 1))
        else: nf += 1
        if os.path.exists(p): os.remove(p)
    if rows:
        R = np.array(rows, dtype=object)
        np.savez(out + ".tmp.npz", id=R[:, 0].astype(str), date=R[:, 1].astype(str), xpos=R[:, 2].astype(float), crln=R[:, 3].astype(float),
                 dsun=R[:, 4].astype(float), hgln=R[:, 5].astype(float), disc=R[:, 6].astype(float), disc_ok=R[:, 7].astype(float), disc_n=R[:, 8].astype(float),
                 ring=R[:, 9].astype(float), ring_ok=R[:, 10].astype(float), ring_n=R[:, 11].astype(float))
        os.replace(out + ".tmp.npz", out)
    return len(ids), nf
if __name__ == "__main__":
    os.makedirs(f"{B}/red", exist_ok=True); os.makedirs(f"{B}/tmp", exist_ok=True); jobs = []
    for desc in DESC:
        for year in range(2020, 2027):
            ids = listing(desc, year); log(f"listing {desc} {year}: {len(ids)}")
            jobs += [(desc, year, i // CH, ids[i:i + CH]) for i in range(0, len(ids), CH)]
    log(f"START {sum(len(j[3]) for j in jobs)} images in {len(jobs)} chunks, {sys.argv[1]} workers"); n = nf = 0
    with Pool(int(sys.argv[1])) as p:
        for i, (a, b) in enumerate(p.imap_unordered(job, jobs)):
            n += a; nf += b
            if (i + 1) % 20 == 0: log(f"chunks {i + 1}/{len(jobs)}, images {n}, failed {nf}")
    log(f"DONE images {n}, failed {nf}")
