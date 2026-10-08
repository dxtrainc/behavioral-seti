#!/usr/bin/env python3
"""BLIND INJECTION TEST, ROUND 2 (BLIND_TEST2_PREREG.txt) - run by the PI, NOT by the analyst.

Four datasets; each independently gets, with probability 0.7, one injection; half of the injections are placed on a
COINCIDENCE-PRONE harmonic (a true-clock harmonic with some wrong-clock harmonic within a quarter of a resolution element,
where round 1's self-masking happens), the other half on a uniformly chosen harmonic; 70% square waves, 30% sinusoids;
amplitude log-uniform 0.5-5x the dataset's measured sensitivity. OS entropy; parameters sealed with the PI's passphrase
(openssl AES-256, PBKDF2); only a commitment hash is printed.
Usage (on zeus, in your own terminal):   python3 ~/blind/make_blind2.py
Test mode (analyst's code check only; ~/blind2_test, passphrase 'test', never the real round): --test
"""
import os, sys, json, secrets, subprocess, getpass, hashlib, datetime, math
import numpy as np
sys.path.insert(0, os.path.expanduser("~/radio"))
import clocks_true as CT
from carrington import L0_deg

TEST = "--test" in sys.argv
OUT = os.path.expanduser("~/blind2_test" if TEST else "~/blind/round2"); os.makedirs(OUT, exist_ok=True)
R = secrets.SystemRandom()
CLOCKS = ["carr", "eq", "core", "carrS", "eqS", "coreS"]
SRC = {"B1": os.path.expanduser("~/radio/norp1min.npz"), "B2": os.path.expanduser("~/harpsn/harpsn_series.npz"),
       "B3": os.path.expanduser("~/sdo/combhmiM_2014.npz"), "B4": os.path.expanduser("~/sdo/comb1700_all.npz")}
SENS = {"B1": 3e-4, "B2": [3e-4, 0.1, 0.03, 0.03], "B3disc": 3e-3, "B3cell": 3e-2, "B4": 1e-4}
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
    mode = "coincidence-prone" if (prone and R.random() < 0.5) else "uniform"
    c, k, pr = R.choice(prone if mode == "coincidence-prone" else cand)
    return c, k, mode, pr
def wave(phase_cycles, k, ph0, kind):
    x = 2 * np.pi * (k * phase_cycles + ph0); return np.sign(np.sin(x)) if kind == "square" else np.sin(x)
def amp(sens): return sens * 10 ** R.uniform(math.log10(0.5), math.log10(5.0))
def kind(): return "square" if R.random() < 0.7 else "sine"

truth = {"created": datetime.datetime.now().isoformat(timespec="seconds"), "salt": secrets.token_hex(16), "round": 2, "items": {}}
# ---- B1 NoRP: additive in ln flux, all four frequencies
Z = dict(np.load(SRC["B1"]))
if R.random() < 0.7:
    span = max(float(Z[f"t{q}"].max() - Z[f"t{q}"].min()) for q in range(4)); c, k, mode, pr = pick("B1", span)
    e = amp(SENS["B1"]); ph0 = R.random(); w = kind()
    for q in range(4):
        t = Z[f"t{q}"]; B = CT.bases(t, carr_phase(t))[c]; Z[f"v{q}"] = (Z[f"v{q}"] + e * wave(B, k, ph0, w)).astype(Z[f"v{q}"].dtype)
    truth["items"]["B1"] = dict(dataset="NoRP", clock=c, k=k, period_h=24 / (k * CT.RATE[c]), waveform=w, placement=mode, coincidence_prone=pr,
                                amp_fraction=e, amp_over_sens=e / SENS["B1"])
else:
    truth["items"]["B1"] = "none"
np.savez(os.path.join(OUT, "B1.npz"), **Z)
# ---- B2 HARPS-N: additive in one of the four series
Z = dict(np.load(SRC["B2"]))
if R.random() < 0.7:
    q = R.randrange(4); t = Z[f"t{q}"]; c, k, mode, pr = pick("B2", float(t.max() - t.min()))
    e = amp(SENS["B2"][q]); ph0 = R.random(); w = kind()
    B = CT.bases(t, carr_phase(t))[c]; Z[f"v{q}"] = (Z[f"v{q}"] + e * wave(B, k, ph0, w)).astype(Z[f"v{q}"].dtype)
    truth["items"]["B2"] = dict(dataset="HARPS-N", series=["contrast", "FWHM", "bisector", "RV"][q], clock=c, k=k, period_min=1440 / (k * CT.RATE[c]),
                                waveform=w, placement=mode, coincidence_prone=pr, amp=e, amp_over_sens=e / SENS["B2"][q])
else:
    truth["items"]["B2"] = "none"
np.savez(os.path.join(OUT, "B2.npz"), **Z)
# ---- B3 HMI |B| 2014: disc (fractional) or one central cell (additive in log)
Z = dict(np.load(SRC["B3"]))
if R.random() < 0.7:
    t = Z["tobs"]; span = float(t.max() - t.min()); B0 = CT.bases(t, Z["phic"] - Z["phic"][0]); ph0 = R.random(); w = kind()
    if R.random() < 0.5:
        c, k, mode, pr = pick("B3disc", span); e = amp(SENS["B3disc"]); Z["disc"] = Z["disc"] * (1 + e * wave(B0[c], k, ph0, w))
        truth["items"]["B3"] = dict(dataset="HMI 2014", target="disc", clock=c, k=k, period_h=24 / (k * CT.RATE[c]), waveform=w, placement=mode,
                                    coincidence_prone=pr, amp_fraction=e, amp_over_sens=e / SENS["B3disc"])
    else:
        c, k, mode, pr = pick("B3cell", span); i = R.randrange(2, 10); j = R.randrange(36); e = amp(SENS["B3cell"])
        Z["cell"] = Z["cell"].copy(); Z["cell"][:, i, j] = Z["cell"][:, i, j] + e * wave(B0[c], k, ph0, w)
        truth["items"]["B3"] = dict(dataset="HMI 2014", target=f"cell lat {-55 + 10 * i:+d} lon {5 + 10 * j}", cell=[i, j], clock=c, k=k,
                                    period_h=24 / (k * CT.RATE[c]), waveform=w, placement=mode, coincidence_prone=pr, amp_fraction=e,
                                    amp_over_sens=e / SENS["B3cell"])
else:
    truth["items"]["B3"] = "none"
np.savez(os.path.join(OUT, "B3.npz"), **Z)
# ---- B4 AIA 1700 A disc, 2010-2025 (16 yr): fractional in disc brightness
Z = dict(np.load(SRC["B4"]))
if R.random() < 0.7:
    t = Z["tobs"]; c, k, mode, pr = pick("B4", float(t.max() - t.min())); e = amp(SENS["B4"]); ph0 = R.random(); w = kind()
    B = CT.bases(t, Z["phic"] - Z["phic"][0])[c]; Z["disc"] = Z["disc"] * (1 + e * wave(B, k, ph0, w))
    truth["items"]["B4"] = dict(dataset="AIA 1700 disc 2010-2025", clock=c, k=k, period_h=24 / (k * CT.RATE[c]), waveform=w, placement=mode,
                                coincidence_prone=pr, amp_fraction=e, amp_over_sens=e / SENS["B4"])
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
