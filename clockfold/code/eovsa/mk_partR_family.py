s = open("/home/dxtra/eovsa/eovsa_scale_aud.py").read()
a = "        nmask += 1; lmin = LPv[near].min()"
assert s.count(a) == 1
s = s.replace(a, a + """
        P0 = {(x[0], x[1], x[2]): x[3] for x in tests(R, 0)}
        odd = [(m, P0.get((name, c, m * k))) for m in (3, 5, 7)]
        odd = [(m, pp) for m, pp in odd if pp is not None and not daynotch(m * f)]
        fam = any(pp < 1e-4 for m, pp in odd)
        print("[R] MASKED TEST %s GHz %s k=%d (%.2f h) p %.1e, masking line %.1e; odd multiples: %s%s" % (name, c, k, 24 / f, p, lmin,
              ", ".join("%dk p %.1e" % (m, pp) for m, pp in odd) or "none in range", "  -> FAMILY CANDIDATE" if fam else ""), flush=True)""")
s = s.replace('if "P" in PARTS: part_p()', 'if False: part_p()')
open("/home/dxtra/eovsa/eovsa_scale_family.py", "w").write(s)
