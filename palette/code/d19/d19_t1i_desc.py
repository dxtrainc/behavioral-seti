# description only (after the result): why does the stacked histogram of N1 groups differ from its local-sky controls?
import numpy as np, sys
p = np.load(sys.argv[1] + "/prep.npz", allow_pickle=True)
u = p["u"]; d = p["d"]; g = p["g"]; eP = p["eP"]; P = p["P"]; ip = p["n1_indptr"]; ind = p["n1_ind"]; idx = p["idx"]
print("shapes", u.shape, idx.shape, ip.shape, ind.shape)
for k in (16, 32):
    st = p["strat%d" % k]; no = p["nonov%d" % k]
    sel = np.where((st == 1) & no)[0]
    print("k", k, "strat values", np.unique(st, return_counts=True), "N1 nonoverlapping groups", len(sel))
    mem = np.unique(idx[sel][:, :k].ravel())
    has = (ip[mem + 1] - ip[mem]) >= 20; mem = mem[has]
    pm = lambda a: np.array([np.mean(a[ind[ip[i]:ip[i + 1]]]) for i in mem])
    psd = np.array([np.std(u[ind[ip[i]:ip[i + 1]]]) for i in mem])
    print("  members with pools", len(mem))
    for nm, a in (("u", u), ("d ly", d), ("G", g), ("eP", eP), ("logP", np.log10(P))):
        m = pm(a)
        print("  %-5s members mean %.4f sd %.4f | their controls mean %.4f | diff %.4f +- %.4f" % (nm, a[mem].mean(), a[mem].std(), m.mean(), (a[mem] - m).mean(), (a[mem] - m).std() / np.sqrt(len(mem))))
    print("  sd of u: members %.4f | within pools (mean) %.4f" % (u[mem].std(), psd.mean()))
    h1 = np.histogram(u[mem], bins=np.arange(-1.0, 1.01, 0.1))[0] / len(mem)
    allc = np.concatenate([ind[ip[i]:ip[i + 1]] for i in mem]); h2 = np.histogram(u[allc], bins=np.arange(-1.0, 1.01, 0.1))[0] / len(allc)
    print("  u histogram, 0.1 dex bins from -1: members ", np.round(h1 * 100, 1).tolist())
    print("                                     controls", np.round(h2 * 100, 1).tolist())
    for lo, hi in ((0, 300), (300, 500), (500, 700), (700, 1305)):
        q = (d[mem] >= lo) & (d[mem] < hi)
        if q.sum() > 50:
            mu = pm(u)[q]
            print("  d %4d-%4d n %6d | u diff %.4f | sd members %.4f pools %.4f | control distance mean %.0f" % (lo, hi, q.sum(), (u[mem][q] - mu).mean(), u[mem][q].std(), psd[q].mean(), pm(d)[q].mean()))
