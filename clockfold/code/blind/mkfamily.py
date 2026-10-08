s = open("/home/dxtra/blind/fold_disc16_masklist.py").read()
a = "allres = {c: [tests(c, s) for s in SC] for c in RATE}"
assert s.count(a) == 1
add = '''
for kk in (42, 126, 210, 294):
    z = 2 * np.mean(Y[1.0] * np.exp(-2j * np.pi * kk * BASE["carr"]))
    print("  FAMILY carr k=%3d (%.2f h): fundamental-amplitude |z| %.3e (ln |B|), phase %+.3f cyc" % (kk, 24 / (kk * RATE["carr"]), abs(z), np.angle(z) / (2 * np.pi)), flush=True)
z42 = 2 * np.mean(Y[1.0] * np.exp(-2j * np.pi * 42 * BASE["carr"]))
print("  implied square-wave amplitude from k=42: %.3e of the disc mean |B| (fractional)" % (abs(z42) * np.pi / 4), flush=True)
'''
open("/home/dxtra/blind/fold_disc16_family.py", "w").write(s.replace(a, a + add))
