#!/usr/bin/env python3
"""BLIND INJECTION TEST, ROUND 10 (BLIND_TEST10_PREREG.txt) - run by the PI, NOT by the analyst.

Four datasets; each independently gets, with probability 0.8, one injection, amplitude log-uniform 2-5x the sensitivity
AT THE INJECTED PERIOD (measured curves). B1, B2, B4 as round 5 (weight 1/k, coincidence-prone half the time, 80% square).
B3 is HMI |B| 2010-2025 (16 yr), ALWAYS injected (round 10) and always ONE CELL, placed for MASKED_CANDIDATE_PREREG Amendment 4: sidereal clock,
coincidence-prone harmonic, 3k above the cell search's k range; sine or square with probability 0.5 each.
OS entropy; parameters sealed with the PI's passphrase
(openssl AES-256, PBKDF2); only a commitment hash is printed.
Usage (on zeus, in your own terminal):   python3 ~/blind/make_blind10.py
Test mode (analyst's code check only; ~/blind10_test, passphrase 'test', never the real round): --test
"""
import os, sys, json, secrets, subprocess, getpass, hashlib, datetime, math
import numpy as np
sys.path.insert(0, os.path.expanduser("~/radio"))
import clocks_true as CT
from carrington import L0_deg

TEST = "--test" in sys.argv
OUT = os.path.expanduser("~/blind10_test" if TEST else "~/blind/round10"); os.makedirs(OUT, exist_ok=True)
R = secrets.SystemRandom()
CLOCKS = ["carr", "eq", "core", "carrS", "eqS", "coreS"]
SRC = {"B1": os.path.expanduser("~/radio/norp1min.npz"), "B2": os.path.expanduser("~/harpsn/harpsn_series.npz"),
       "B3": os.path.expanduser("~/sdo/combhmiM_all.npz"), "B4": os.path.expanduser("~/sdo/comb1700_all.npz")}
# measured sensitivity curves (SENS_CURVES_RESULT.txt, sha256 36d574ae...): period (h) -> smallest amplitude found every trial
CURVE = {
 "B1": ([1.28, 1.67, 2.15, 2.81, 3.64, 4.64, 6.23, 7.61], [1e-4, 1e-4, 3e-4, 3e-4, 3e-4, 3e-4, 1e-3, 1e-3]),   # NoRP, best frequency
 "B2_0": ([0.33, 0.48, 0.68, 0.97, 1.38, 1.97, 2.8, 3.9], [1e-4, 3e-4, 3e-4, 3e-4, 3e-4, 3e-4, 3e-4, 3e-4]),   # contrast (%)
 "B2_1": ([0.33, 3.9], [3e-2, 3e-2]), "B2_2": ([0.33, 3.9], [3e-2, 3e-2]),                                  # FWHM, bisector (m/s)
 "B2_3": ([0.33, 0.48, 3.9], [1e-2, 3e-2, 3e-2]),                                                            # RV (m/s)
 "B3disc": ([2.21, 3.66, 6.23, 10.39, 17.23, 28.46, 50.35, 81.83], [3e-4, 3e-4, 1e-3, 3e-4, 1e-3, 1e-3, 3e-3, 1e-2]),   # HMI 16-yr disc
 "B3cell": ([2.21, 3.06, 4.14, 5.69, 7.61, 10.73, 14.88, 20.46], [1e-2, 1e-2, 1e-2, 1e-2, 1e-2, 1e-2, 3e-2, 3e-2]),   # HMI 16-yr cells (SENS_CURVES_RESULT4)
 "B4": ([1.28, 2.31, 4.2, 7.61, 13.64, 27.28, 46.76, 81.83], [3e-5, 1e-4, 1e-4, 1e-4, 1e-4, 1e-4, 3e-4, 3e-4])}
def sens_at(key, period_h):
    P, S = CURVE[key]; return float(10 ** np.interp(math.log10(period_h), np.log10(P), np.log10(S)))
# each pipeline's tested harmonics: (k range, period range in days)
KR = {"B1": (8, 512, 1.28 / 24, 8 / 24), "B2": (8, 3000, 20 / 1440, 4 / 24), "B3disc": (8, 300, 0, 99), "B3cell": (32, 300, 0, 99),
      "B4": (8, 512, 0, 99)}
rng = np.random.default_rng(11); SC = 1 + rng.choice([-1, 1], 40) * rng.uniform(0.015, 0.025, 40)   # the pipelines' wrong clocks

def carr_phase(t):
    L0 = L0_deg(t); fr = (-L0 / 360.0) % 1.0; return fr + np.round(t / 27.2753 - fr)
def ks_of(c, key):
    k0, k1, pmin, pmax = KR[key]; ks = np.arange(k0, k1 + 1); per = 1 / (ks * CT.RATE[c]); return ks[(per >= pmin) & (per <= pmax)]
def notched(f): return min(abs(f - round(f)), abs(f - round(f * 0.99727) / 0.99727)) <= 0.12 and f > 0.5
def candidates(key, span):
    """(clock, k, coincidence-prone?) for every eligible true test"""
    fw = np.sort(np.concatenate([(ks_of(c, key)[None, :] * CT.RATE[c] * SC[:, None]).ravel() for c in CLOCKS])); tol = 0.25 / span
    out = []
    for c in CLOCKS:
        for k in ks_of(c, key):
            f = k * CT.RATE[c]
            if notched(f): continue
            i = np.searchsorted(fw, f); d = min(abs(f - fw[max(i - 1, 0)]), abs(fw[min(i, len(fw) - 1)] - f))
            out.append((c, int(k), bool(d < tol)))
    return out
def pick(key, span):
    cand = candidates(key, span); prone = [x for x in cand if x[2]]
    mode = "coincidence-prone" if (prone and R.random() < 0.5) else "any"
    pool = prone if mode == "coincidence-prone" else cand
    c, k, pr = R.choices(pool, weights=[1.0 / x[1] for x in pool])[0]
    return c, k, mode, pr
SIDEREAL = ("carrS", "eqS", "coreS")
def pick_target(key, span):
    cand = candidates(key, span); kmax = {c: int(ks_of(c, key).max()) for c in CLOCKS}
    pool = [x for x in cand if x[0] in SIDEREAL and x[2] and 3 * x[1] > kmax[x[0]]]
    c, k, pr = R.choices(pool, weights=[1.0 / x[1] for x in pool])[0]
    return c, k, "sidereal, coincidence-prone, 3k out of range", pr
def wave(phase_cycles, k, ph0, kind):
    x = 2 * np.pi * (k * phase_cycles + ph0); return np.sign(np.sin(x)) if kind == "square" else np.sin(x)
def amp(sens): return sens * 10 ** R.uniform(math.log10(2.0), math.log10(5.0))
def kind(): return "square" if R.random() < 0.8 else "sine"
def ph(c, k): return 24.0 / (k * CT.RATE[c])

truth = {"created": datetime.datetime.now().isoformat(timespec="seconds"), "salt": secrets.token_hex(16), "round": 10, "items": {}}
# ---- B1 NoRP: additive in ln flux, all four frequencies
Z = dict(np.load(SRC["B1"]))
if R.random() < 0.8:
    span = max(float(Z[f"t{q}"].max() - Z[f"t{q}"].min()) for q in range(4)); c, k, mode, pr = pick("B1", span)
    e = amp(S0 := sens_at("B1", ph(c, k))); ph0 = R.random(); w = kind()
    for q in range(4):
        t = Z[f"t{q}"]; B = CT.bases(t, carr_phase(t))[c]; Z[f"v{q}"] = (Z[f"v{q}"] + e * wave(B, k, ph0, w)).astype(Z[f"v{q}"].dtype)
    truth["items"]["B1"] = dict(dataset="NoRP", clock=c, k=k, period_h=24 / (k * CT.RATE[c]), waveform=w, placement=mode, coincidence_prone=pr,
                                amp_fraction=e, amp_over_sens=e / S0, sens_at_period=S0)
else:
    truth["items"]["B1"] = "none"
np.savez(os.path.join(OUT, "B1.npz"), **Z)
# ---- B2 HARPS-N: additive in one of the four series
Z = dict(np.load(SRC["B2"]))
if R.random() < 0.8:
    q = R.randrange(4); t = Z[f"t{q}"]; c, k, mode, pr = pick("B2", float(t.max() - t.min()))
    e = amp(S0 := sens_at(f"B2_{q}", ph(c, k))); ph0 = R.random(); w = kind()
    B = CT.bases(t, carr_phase(t))[c]; Z[f"v{q}"] = (Z[f"v{q}"] + e * wave(B, k, ph0, w)).astype(Z[f"v{q}"].dtype)
    truth["items"]["B2"] = dict(dataset="HARPS-N", series=["contrast", "FWHM", "bisector", "RV"][q], clock=c, k=k, period_min=1440 / (k * CT.RATE[c]),
                                waveform=w, placement=mode, coincidence_prone=pr, amp=e, amp_over_sens=e / S0, sens_at_period=S0)
else:
    truth["items"]["B2"] = "none"
np.savez(os.path.join(OUT, "B2.npz"), **Z)
# ---- B3 HMI |B| 2010-2025 (16 yr): always one central cell (additive in log), targeted at Amendment 4
Z = dict(np.load(SRC["B3"]))
if True:                                                              # round 10: B3 is ALWAYS injected (the cell rule must be exercised)
    t = Z["tobs"]; span = float(t.max() - t.min()); B0 = CT.bases(t, Z["phic"] - Z["phic"][0]); ph0 = R.random(); w = "square" if R.random() < 0.5 else "sine"
    if False:
        c, k, mode, pr = pick("B3disc", span); e = amp(S0 := sens_at("B3disc", ph(c, k))); Z["disc"] = Z["disc"] * (1 + e * wave(B0[c], k, ph0, w))
        truth["items"]["B3"] = dict(dataset="HMI 2014", target="disc", clock=c, k=k, period_h=24 / (k * CT.RATE[c]), waveform=w, placement=mode,
                                    coincidence_prone=pr, amp_fraction=e, amp_over_sens=e / S0, sens_at_period=S0)
    else:
        c, k, mode, pr = pick_target("B3cell", span); i = R.randrange(2, 10); j = R.randrange(36); e = amp(S0 := sens_at("B3cell", ph(c, k)))
        Z["cell"] = Z["cell"].copy(); Z["cell"][:, i, j] = Z["cell"][:, i, j] + e * wave(B0[c], k, ph0, w)
        truth["items"]["B3"] = dict(dataset="HMI 2010-2025", target=f"cell lat {-55 + 10 * i:+d} lon {5 + 10 * j}", cell=[i, j], clock=c, k=k,
                                    period_h=24 / (k * CT.RATE[c]), waveform=w, placement=mode, coincidence_prone=pr, amp_fraction=e,
                                    amp_over_sens=e / S0, sens_at_period=S0)
else:
    truth["items"]["B3"] = "none"
np.savez(os.path.join(OUT, "B3.npz"), **Z)
# ---- B4 AIA 1700 A disc, 2010-2025 (16 yr): fractional in disc brightness
Z = dict(np.load(SRC["B4"]))
if R.random() < 0.8:
    t = Z["tobs"]; c, k, mode, pr = pick("B4", float(t.max() - t.min())); e = amp(S0 := sens_at("B4", ph(c, k))); ph0 = R.random(); w = kind()
    B = CT.bases(t, Z["phic"] - Z["phic"][0])[c]; Z["disc"] = Z["disc"] * (1 + e * wave(B, k, ph0, w))
    truth["items"]["B4"] = dict(dataset="AIA 1700 disc 2010-2025", clock=c, k=k, period_h=24 / (k * CT.RATE[c]), waveform=w, placement=mode,
                                coincidence_prone=pr, amp_fraction=e, amp_over_sens=e / S0, sens_at_period=S0)
else:
    truth["items"]["B4"] = "none"
np.savez(os.path.join(OUT, "B4.npz"), **Z)

# ---- seal
blob = json.dumps(truth, sort_keys=True).encode(); commit = hashlib.sha256(blob).hexdigest()
pw = "test" if TEST else getpass.getpass("Blind-test passphrase (not echoed; keep it safe): ")
if not TEST and pw != getpass.getpass("Repeat passphrase: "): sys.exit("passphrases differ; nothing sealed (rerun)")
tmp = os.path.join("/dev/shm", "bt_" + secrets.token_hex(8)); fd = os.open(tmp, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
os.write(fd, blob); os.close(fd)
try:
    enc = subprocess.run(["openssl", "enc", "-aes-256-cbc", "-pbkdf2", "-iter", "200000", "-salt", "-pass", "stdin", "-in", tmp,
                          "-out", os.path.join(OUT, "SEALED_TRUTH.enc")], input=pw.encode() + b"\n", capture_output=True)
finally:
    os.remove(tmp)
if enc.returncode: sys.exit("openssl failed: " + enc.stderr.decode()[:200])
line = f"{datetime.datetime.now().isoformat(timespec='seconds')} commitment sha256(truth) {commit}  sealed {os.path.join(OUT, 'SEALED_TRUTH.enc')}"
open(os.path.join(OUT, "COMMITMENT.txt"), "w").write(line + "\n")
print("Blinded datasets written:", ", ".join(os.path.join(OUT, f"B{i}.npz") for i in (1, 2, 3, 4)))
print(line)
print("Nothing about the injections was printed or stored in the clear. Give the analyst only this commitment line.")
