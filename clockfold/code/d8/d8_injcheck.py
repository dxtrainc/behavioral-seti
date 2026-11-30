import sys, numpy as np
sys.argv = ["d8_inject.py", "d8_series.npz", "/dev/null", "1"]
exec(open("d8_inject.py").read().split('if __name__ == "__main__":')[0])
sys.argv = ["fold_d8.py", "d8_series.npz", "runs/x", "0", "1", "1"]
src = open("fold_d8.py").read().split("if __name__")[0]; ns = {"__file__": "fold_d8.py", "__name__": "foldmod"}; exec(src, ns)
for tg, ref in (("line", ns["series"]("F1v", J_LINE)), ("group", ns["series"]("F2v", "Fe II")), ("alpha", ns["series"]("F3alpha", 0))):
    a = inject(tg, "carr", 300, 0.0, 0.0); m = np.isfinite(a) & np.isfinite(ref)
    print(f"{tg}: zero-amplitude injection vs registered series: max |diff| {np.max(np.abs(a[m] - ref[m])):.2e} (rms of series {np.std(ref[m]):.3g}); finite match {np.array_equal(np.isfinite(a), np.isfinite(ref))}")
a = inject("group", "carr", 300, 10.0, 0.3); ref = ns["series"]("F2v", "Fe II"); d = a - ref
print(f"group, 10 m/s square wave: injected minus original: median |diff| {np.nanmedian(np.abs(d)):.2f} m/s (V0 absorbs part of it)")
