#!/usr/bin/env python3
"""D7 EXAMINATION, step 1 (after the background gates; D7_PREREG DECISION, Amendments 3 (6) and 5): only fold types whose
background gate passed are given. At the combined THRESHOLD: (a) random keys: fraction whose best examined test crosses
(<= 2.5%, else the threshold becomes the random keys' 2.5% quantile); (b) registered-run wrong clocks crossing (leave-one-out);
(c) unmasked real-key crossings; (d) masked real-key tests below the threshold with MASKED_CANDIDATE rule 2 / family verdicts
(peak rule needed otherwise). Writes OUT.json with every candidate for the registered follow-ups (halves, era split, peak rule).
Usage: d7_examine.py THRESHOLD OUT.json SEG:TYPE:DIR [SEG:TYPE:DIR ...]   (TYPE rot | pm)"""
import sys, glob, json, numpy as np
THR, OUTJ = float(sys.argv[1]), sys.argv[2]; specs = [a.split(":", 2) for a in sys.argv[3:]]
CLK = ["carr", "eq", "core", "carrS", "eqS", "coreS"]; res = dict(threshold=THR, parts=[], candidates=[])
best = {}
for seg, typ, d in specs:
    Z = [np.load(f, allow_pickle=True) for f in sorted(glob.glob(f"{d}/{'chunk' if typ == 'rot' else 'pm_chunk'}_*.npz"))]
    keys = np.concatenate([np.arange(int(z["k0"]), int(z["k1"])) for z in Z]); nreal = int(Z[0]["nreal"])
    mp = np.concatenate([np.atleast_2d(np.asarray(z["minp"], float).T).T for z in Z]); ak = np.concatenate([np.atleast_2d(np.asarray(z["argk"]).T).T for z in Z])
    loo = np.min(np.stack([z["loo"] for z in Z]), 0); clocks = CLK if typ == "rot" else ["pmode"]
    for i, k in enumerate(keys): best[(seg, int(k))] = min(best.get((seg, int(k)), 1.0), float(mp[i].min()))
    real = keys < nreal; unm = [(int(keys[i]), clocks[j], int(ak[i, j]), float(mp[i, j])) for i, j in zip(*np.nonzero(mp < THR)) if real[i]]
    M = [r for z in Z for r in z["masked"] if int(r[0]) < nreal and float(r[4]) < THR]
    masked = [dict(key=int(r[0]), clock=str(r[1]), k=int(r[2]), f=float(r[3]), p=float(r[4]), line=float(r[5]), family=float(r[6]),
                   rule2=bool(float(r[4]) <= 1e-3 * float(r[5])), fam=bool(float(r[6]) < 1e-4)) for r in M]
    part = dict(segment=seg, type=typ, keys_real=int(real.sum()), keys_random=int((~real).sum()), wrong_clocks_crossing=int((loo < THR).sum()),
                lowest_loo=[float(x) for x in np.sort(loo)[:3]], unmasked_crossings=len(unm), masked_below=len(masked))
    res["parts"].append(part)
    print(f"== segment {seg} {typ}: real keys {part['keys_real']}, random {part['keys_random']}; registered-run wrong clocks crossing {part['wrong_clocks_crossing']}/40 "
          f"(lowest LOO {part['lowest_loo'][0]:.2e}); unmasked real crossings {len(unm)}; masked real tests below threshold {len(masked)}")
    for u in sorted(unm, key=lambda x: x[3])[:20]: print(f"   UNMASKED key #{u[0]} {u[1]} k={u[2]} p {u[3]:.2e}")
    for m in sorted(masked, key=lambda x: x["p"])[:20]:
        v = "masked candidate (rule 2)" if m["rule2"] else "masked candidate (family)" if m["fam"] else "peak rule needed"
        print(f"   MASKED key #{m['key']} {m['clock']} k={m['k']} f={m['f']:.4f} p {m['p']:.2e} line {m['line']:.2e} family {m['family']:.2e} -> {v}")
    res["candidates"] += [dict(segment=seg, type=typ, kind="unmasked", key=u[0], clock=u[1], k=u[2], p=u[3]) for u in unm]
    res["candidates"] += [dict(segment=seg, type=typ, kind="masked", **m) for m in masked]
for seg in sorted(set(s for s, _, _ in specs)):
    nreal = None
    for s_, typ, d in specs:
        if s_ == seg: nreal = int(np.load(sorted(glob.glob(f"{d}/{'chunk' if typ == 'rot' else 'pm_chunk'}_*.npz"))[0])["nreal"])
    rv = np.array([v for (s_, k), v in best.items() if s_ == seg and k >= nreal]); fr = float(np.mean(rv < THR)) if len(rv) else 0.0
    q = float(np.quantile(rv, 0.025)) if len(rv) else THR
    print(f"== segment {seg} random keys: {len(rv)}; best examined test crossing {int((rv < THR).sum())} ({fr:.2%}) "
          f"[{'OK <= 2.5%' if fr <= 0.025 else 'EXCEEDS 2.5%: threshold set from random keys -> ' + f'{q:.2e}'}]")
    res.setdefault("random", {})[seg] = dict(n=len(rv), crossing_fraction=fr, q025=q)
json.dump(res, open(OUTJ, "w"), indent=1); print(f"candidates written: {len(res['candidates'])} -> {OUTJ}")
