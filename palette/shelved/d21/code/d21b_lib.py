#!/usr/bin/env python3
"""D21 part B, shared code. A Study wraps the SEALED scoring module of D18, D19 or D20 (imported, not copied) and gives,
for one stratum of its registered primary pass (1 = local-sky controls N1, the primary; 2 = scan-matched N2, description
only), the map e = max over keys of z / (the key's sealed threshold):
  D18, D19: unison (a) and stability (t2) at k = 16, 32, 64      D20: the grey statistic (g) at k = 16, 32, 64
Null map r of phase p replays the study's own stream default_rng([study, p, r]); draw_n1 is the first use of that stream
in every sealed realisation and draw_n2 the second, so the values are the ones the study's own null run produced.
tmax(): the largest, over sets of one centre per map that are mutually within RADIUS, of the smallest e."""
import os, sys, json, math, importlib
import numpy as np
from scipy.spatial import cKDTree
H = os.path.expanduser; KS = (16, 32, 64); RADIUS = 60.0
CONF = {"d18": (18, "~/d18", "d18_run", "d18_balance", ["x", "maps", "~/d18/prep/B", "~/d18/runs/B", "1"], "~/d18/runs/B"),
        "d19": (19, "~/d19", "d19_run", "d19_balance", ["x", "maps", "~/d19/prep/T", "~/d19/runs/T", "1"], "~/d19/runs/T"),
        "d20": (20, "~/d20", "d20_run", "d20_balance", ["x", "maps", "~/d20/runs/K"], "~/d20/runs/K")}


class Study:
    def __init__(self, name, st=1):
        self.name = name; self.st = st; self.seed, home, mod, bal, argv, run = CONF[name]; self.run = H(run)
        sys.path.insert(0, H(home)); keep = sys.argv; sys.argv = argv; self.D = D = importlib.import_module(mod); sys.argv = keep
        B = importlib.import_module(bal); self.S = dict(np.load(os.path.join(self.run, "std.npz")))
        self.mx = json.load(open(os.path.join(self.run, "maxt.json"))); _, _, _, self.zthr = B.thresholds(self.mx["per_stat"])
        bad = set(json.load(open(os.path.join(self.run, "NOT_CALIBRATED.json"))))
        self.stats = ("g",) if name == "d20" else ("a", "t2")
        self.keys = [(s, k) for s in self.stats for k in KS if "%d_%s%d" % (st, s, k) in self.zthr and "%d_%s%d" % (st, s, k) not in bad and len(D.ROWS[(k, st)])]
        self.rows = {k: D.ROWS[(k, st)] for k in KS}
        self.cols = np.unique(np.concatenate([self.rows[k] for s, k in self.keys]))          # group rows that have an N1 key
        self.pos = {k: np.searchsorted(self.cols, self.rows[k]) for k in KS}
        self.centre = D.Z["live"][self.cols]; self.xyz = D.Z["xyz"][self.centre].astype("f8")
        self.fcl = {k: D.Z["fcl%d" % k] for k in KS}
        self.Q = {x: D.Q[x] for x in ("cells", "zsort", "zptr", "cell", "z", "cm", "tot")} if name == "d20" else None   # read now: an open npz must not be shared by worker processes

    # ---- per-key z of the N1 groups from star values ----
    def z_from(self, vals, rows=None, ks=None):
        """vals: D18/D19 (u, v) star arrays; D20 the q star array. Returns {(stat, k): z over ROWS[(k, 1)] (or the given rows)}"""
        D, S, out = self.D, self.S, {}
        for s, k in self.keys:
            if ks and k not in ks:
                continue
            rw = self.rows[k] if rows is None else rows[k]
            if self.name == "d20":
                mem = D.IDX[rw, :k]; W = D.W0[mem]; den = np.sqrt((W * W).sum(axis=1))
                with np.errstate(invalid="ignore", divide="ignore"):
                    x = -(W * vals[mem]).sum(axis=1) / den; z = (x - S["mu%d" % k][rw]) / S["sd%d" % k][rw]
                z[~(S["sd%d" % k][rw] > 0)] = np.nan
            else:
                u, v = vals; mem = D.IDX[rw, :k]
                x = D.unison(np.sort(u[mem], axis=1), D.W_UNI) if s == "a" else (-(v[mem] - 0.5).sum(axis=1) * math.sqrt(12.0 / k)).astype(np.float32)
                mu, sd, nn = S["mu_%s%d" % (s, k)][rw], S["sd_%s%d" % (s, k)][rw], S["n_%s%d" % (s, k)][rw]
                with np.errstate(invalid="ignore", divide="ignore"):
                    z = (x - mu) / sd
                z[~((sd > 0) & (nn >= 100))] = np.nan
            out[(s, k)] = z
        return out

    def emap(self, zs):
        e = np.full(len(self.cols), -np.inf)
        for (s, k), z in zs.items():
            np.fmax.at(e, self.pos[k], np.where(np.isfinite(z), z / self.zthr["%d_%s%d" % (self.st, s, k)], -np.inf))
        return e

    def null_draw(self, phase, r):
        """donor index of every star for this stratum, and the stars whose value is set to zero (D20 only)"""
        D = self.D; rng = np.random.default_rng([self.seed, phase, r])
        if self.name == "d20":
            d1, t1 = D.draw_n1(rng)
            if self.st == 1:
                return d1, t1
            d2, t2 = D.draw_n2(rng); return d2, t2[D.VALID[t2]]
        d1 = D.draw_n1(rng)
        if self.st == 1:
            return d1, None
        return D.draw_n2(rng)[0], None

    def values(self, don, zero=None):
        D = self.D
        if self.name == "d20":
            q = D.Q0[don]
            if zero is not None:
                q[zero] = 0.0
            return q
        return D.U0_[don], D.V0_[don]

    def null_values(self, phase, r):
        return self.values(*self.null_draw(phase, r))

    def inject(self, vals, don, stars, u0, rng):
        """the injected pattern on the given stars: D18/D19 a shared period for class (u0, each star's own period error) and
        high stability (v = 0.05), as the sealed d18_inject.py; D20 'grey' as the sealed d20_inject.py (index moved down by
        the cell median, own noise kept). vals are the background values, don the donor of each star (identity for real)."""
        D = self.D
        if self.name == "d20":
            from scipy.stats import norm
            Q = self.Q; q = vals.copy(); cells, zsort, zptr = Q["cells"], Q["zsort"], Q["zptr"]
            for s_ in stars:
                b = don[s_]
                if not D.VALID[s_] or not D.VALID[b] or Q["cell"][b] < 0:
                    continue
                ci = np.searchsorted(cells, Q["cell"][b]); zz = zsort[zptr[ci]:zptr[ci + 1]]
                q[s_] = norm.ppf((np.searchsorted(zz, Q["z"][b] - Q["cm"][b] / Q["tot"][b]) + 0.5) / (len(zz) + 1.0))
            return q
        u, v = vals[0].copy(), vals[1].copy()
        u[stars] = u0 + rng.standard_normal(len(stars)) * D.E0_[stars] / math.log(10); v[stars] = 0.05
        return u, v

    def real_values(self):
        D = self.D; return D.Q0 if self.name == "d20" else (D.U0_, D.V0_)

    def real_map_sealed(self):
        """the map from the z values the sealed run wrote (real.npz); used to check that z_from reproduces them"""
        R = np.load(os.path.join(self.run, "real.npz")); zs = {}
        for s, k in self.keys:
            zs[(s, k)] = (R["z%d" % k] if self.name == "d20" else R["z_%s%d" % (s, k)])[self.rows[k]]
        return self.emap(zs)

    def keymax(self, zs):
        return {"%d_%s%d" % (self.st, s, k): float(np.nanmax(z)) for (s, k), z in zs.items()}


def tmax(X, E, radius=RADIUS, m0=256, where=False):
    """X, E: lists (2 or 3 maps) of centre positions and e values. Largest min(e) over mutually-near sets, one per map.
    Exact: the search is over the top-M centres of each map and M grows until the answer is above every map's M-th value.
    where=True also returns the indices of the best set."""
    n = [len(e) for e in E]; M = m0; order = [np.argsort(-e) for e in E]
    while True:
        top = [o[:M] for o in order]; cut = max(E[i][top[i][-1]] if M < n[i] else -np.inf for i in range(len(E)))
        T = [cKDTree(X[i][top[i]]) for i in range(len(E))]; best = -np.inf; arg = None
        nb = T[0].query_ball_tree(T[1], radius)
        if len(E) == 2:
            for a, js in enumerate(nb):
                ea = E[0][top[0][a]]
                if js and ea > best:
                    jj = top[1][js]; j = jj[np.argmax(E[1][jj])]; v = min(ea, E[1][j])
                    if v > best:
                        best = v; arg = (int(top[0][a]), int(j))
        else:
            nc = T[0].query_ball_tree(T[2], radius)
            for a, js in enumerate(nb):
                ea = E[0][top[0][a]]
                if not js or not nc[a] or ea <= best:
                    continue
                cs = top[2][np.array(nc[a])]; xc = X[2][cs]; ec = E[2][cs]
                for j in js:
                    eb = E[1][top[1][j]]
                    if min(ea, eb) <= best:
                        continue
                    near = np.where(((xc - X[1][top[1][j]]) ** 2).sum(axis=1) <= radius ** 2)[0]
                    if len(near):
                        c = near[np.argmax(ec[near])]; v = min(ea, eb, ec[c])
                        if v > best:
                            best = v; arg = (int(top[0][a]), int(top[1][j]), int(cs[c]))
        if best >= cut or M >= max(n):
            return (float(best), arg) if where else float(best)
        M *= 4


COMBOS = (("d18", "d19"), ("d18", "d20"), ("d19", "d20"), ("d18", "d19", "d20"))
ALPHA = 0.0025


def pvalue(combo, X, ER, EN):
    """ER: the 'real' map of each study; EN: its null maps. T on the real maps; null: each study's null maps in turn with the
    other maps real; p = the largest of the tail fractions (number of null values >= T) / (number of null maps)."""
    T = tmax([X[a] for a in combo], [ER[a] for a in combo]); p = 0.0
    for a in combo:
        if not np.isfinite(T):
            return T, 1.0
        k = 0
        for r in range(len(EN[a])):
            k += tmax([X[b] for b in combo], [EN[b][r] if b == a else ER[b] for b in combo]) >= T
        p = max(p, k / len(EN[a]))
    return T, p
