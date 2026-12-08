import os, numpy as np, roman_datamodels as rdm, warnings; warnings.filterwarnings("ignore")
H = os.path.expanduser("~/roman/"); Z = np.load(H + "phot_wfi08.npz"); good = (Z["sx"] < 1.6) & (Z["sy"] < 1.6); n = Z["names"]; t = Z["t"]
x = Z["x"]; y = Z["y"]; gi = np.where(good)[0]
print("exposure-to-exposure shifts (px), sharp exposures:")
for a, b in zip(gi[:-1], gi[1:]):
    dx = np.nanmedian(x[:, b] - x[:, a]); dy = np.nanmedian(y[:, b] - y[:, a]); sc = np.nanstd((x[:, b] - x[:, a]) - dx)
    print("  %s -> %s  dt %7.1f min  dx %8.3f dy %8.3f  (star-to-star rms %.3f)" % (n[a][13:25], n[b][13:25], (t[b] - t[a]) * 1440, dx, dy, sc))
