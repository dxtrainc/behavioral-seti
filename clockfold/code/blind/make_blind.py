#!/usr/bin/env python3
"""BLIND INJECTION TEST (BLIND_TEST_PREREG.txt) - run by the PI, NOT by the analyst.

Draws secret injections from OS entropy, writes blinded copies of three datasets, and seals the parameters with a
passphrase typed at a hidden prompt (openssl AES-256, PBKDF2). Prints NOTHING about the injections: only file names
and a commitment hash. Some datasets may receive no injection at all.

Usage (on zeus, in your own terminal):   python3 ~/blind/make_blind.py
Test mode (analyst's code check only; writes ~/blind_test, passphrase 'test', never used for the real round):
                                          python3 ~/blind/make_blind.py --test
"""
import os, sys, json, secrets, subprocess, getpass, hashlib, datetime, math
import numpy as np
sys.path.insert(0, os.path.expanduser("~/radio"))
import clocks_true as CT
from carrington import L0_deg

TEST = "--test" in sys.argv
OUT = os.path.expanduser("~/blind_test" if TEST else "~/blind/round1")
os.makedirs(OUT, exist_ok=True)
R = secrets.SystemRandom()                        # OS entropy: not reproducible from any seed the analyst could see
CLOCKS = ["carr", "eq", "core", "carrS", "eqS", "coreS"]
SRC = {"B1": os.path.expanduser("~/radio/norp1min.npz"),        # NoRP 1-min, 4 frequencies
       "B2": os.path.expanduser("~/harpsn/harpsn_series.npz"),  # HARPS-N CCF contrast, FWHM, bisector, RV
       "B3": os.path.expanduser("~/sdo/combhmiM_2014.npz")}     # HMI |B| 2014: disc + 10-deg cells (log)
SENS = {"B1": 3e-4, "B2": [3e-4, 0.1, 0.03, 0.03], "B3disc": 3e-3, "B3cell": 3e-2}   # measured 5/5 depths (erratum)
PBAND = {"B1": (1.28 / 24, 8 / 24), "B2": (20 / 1440, 4 / 24), "B3": (1 / (300 * CT.RATE["carr"]), 0.85)}

def carr_phase(t):
    L0 = L0_deg(t); fr = (-L0 / 360.0) % 1.0; return fr + np.round(t / 27.2753 - fr)
def pick_k(clock, band):
    lo, hi = band
    ks = [k for k in range(8, 4001) if lo <= 1 / (k * CT.RATE[clock]) <= hi]
    ok = []
    for k in ks:
        f = k * CT.RATE[clock]
        if min(abs(f - round(f)), abs(f - round(f * 0.99727) / 0.99727)) > 0.12: ok.append(k)   # outside day/orbit notches
    return R.choice(ok)
def square(phase_cycles, k, ph0): return np.sign(np.sin(2 * np.pi * (k * phase_cycles + ph0)))
def amp(sens): return sens * 10 ** R.uniform(math.log10(0.5), math.log10(5.0))

truth = {"created": datetime.datetime.now().isoformat(timespec="seconds"), "salt": secrets.token_hex(16), "items": {}}
# ---- B1: NoRP (stored as natural-log flux), fractional modulation = additive in log, all four frequencies
Z = dict(np.load(SRC["B1"]))
if R.random() < 0.6:
    c = R.choice(CLOCKS); k = pick_k(c, PBAND["B1"]); e = amp(SENS["B1"]); ph0 = R.random()
    for q in range(4):
        t = Z[f"t{q}"]; B = CT.bases(t, carr_phase(t))[c]; Z[f"v{q}"] = (Z[f"v{q}"] + e * square(B, k, ph0)).astype(Z[f"v{q}"].dtype)   # v = LOG flux: additive = fractional
    truth["items"]["B1"] = dict(dataset="NoRP", clock=c, k=k, period_h=24 / (k * CT.RATE[c]), amp_fraction=e, amp_over_sens=e / SENS["B1"])
else:
    truth["items"]["B1"] = "none"
np.savez(os.path.join(OUT, "B1.npz"), **Z)
# ---- B2: HARPS-N, additive in one of the four series (native units)
Z = dict(np.load(SRC["B2"]))
if R.random() < 0.6:
    q = R.randrange(4); c = R.choice(CLOCKS); k = pick_k(c, PBAND["B2"]); e = amp(SENS["B2"][q]); ph0 = R.random()
    t = Z[f"t{q}"]; B = CT.bases(t, carr_phase(t))[c]; Z[f"v{q}"] = (Z[f"v{q}"] + e * square(B, k, ph0)).astype(Z[f"v{q}"].dtype)
    truth["items"]["B2"] = dict(dataset="HARPS-N", series=["contrast", "FWHM", "bisector", "RV"][q], clock=c, k=k,
                               period_min=1440 / (k * CT.RATE[c]), amp=e, amp_over_sens=e / SENS["B2"][q])
else:
    truth["items"]["B2"] = "none"
np.savez(os.path.join(OUT, "B2.npz"), **Z)
# ---- B3: HMI 2014, either the disc (fractional) or one central cell (log |B|, additive = fractional)
Z = dict(np.load(SRC["B3"]))
if R.random() < 0.6:
    c = R.choice(CLOCKS); k = pick_k(c, PBAND["B3"]); ph0 = R.random()
    t = Z["tobs"]; B = CT.bases(t, Z["phic"] - Z["phic"][0])[c]; sq = square(B, k, ph0)
    if R.random() < 0.5:
        e = amp(SENS["B3disc"]); Z["disc"] = Z["disc"] * (1 + e * sq)
        truth["items"]["B3"] = dict(dataset="HMI 2014", target="disc", clock=c, k=k, period_h=24 / (k * CT.RATE[c]), amp_fraction=e, amp_over_sens=e / SENS["B3disc"])
    else:
        i = R.randrange(2, 10); j = R.randrange(36); e = amp(SENS["B3cell"])        # latitude rows -35..+35 deg (central disc)
        Z["cell"] = Z["cell"].copy(); Z["cell"][:, i, j] = Z["cell"][:, i, j] + e * sq
        truth["items"]["B3"] = dict(dataset="HMI 2014", target=f"cell lat {-55 + 10 * i:+d} lon {5 + 10 * j}", cell=[i, j], clock=c, k=k,
                                   period_h=24 / (k * CT.RATE[c]), amp_fraction=e, amp_over_sens=e / SENS["B3cell"])
else:
    truth["items"]["B3"] = "none"
np.savez(os.path.join(OUT, "B3.npz"), **Z)

# ---- seal: encrypt the truth with the PI's passphrase; print only a commitment
blob = json.dumps(truth, sort_keys=True).encode()
commit = hashlib.sha256(blob).hexdigest()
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
print("Blinded datasets written:", ", ".join(os.path.join(OUT, f"B{i}.npz") for i in (1, 2, 3)))
print(line)
print("Nothing about the injections was printed or stored in the clear. Give the analyst only this commitment line.")
