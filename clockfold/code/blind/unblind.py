#!/usr/bin/env python3
"""BLIND INJECTION TEST - unblinding, run by the PI AFTER the analyst's report is sealed.
Decrypts the truth with the passphrase (hidden prompt), checks it against the commitment, prints it, and checks that the
analyst's report still matches the checksum recorded before unblinding.
Usage:  python3 ~/blind/unblind.py [~/blind/round1]      (test: python3 ~/blind/unblind.py ~/blind_test --test)"""
import os, sys, json, hashlib, subprocess, getpass
D = os.path.expanduser(sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith("--") else "~/blind/round1")
pw = "test" if "--test" in sys.argv else getpass.getpass("Blind-test passphrase: ")
r = subprocess.run(["openssl", "enc", "-d", "-aes-256-cbc", "-pbkdf2", "-iter", "200000", "-pass", "stdin",
                    "-in", os.path.join(D, "SEALED_TRUTH.enc")], input=pw.encode() + b"\n", capture_output=True)
if r.returncode: sys.exit("decryption failed (wrong passphrase?)")
blob = r.stdout; commit = hashlib.sha256(blob).hexdigest()
rec = open(os.path.join(D, "COMMITMENT.txt")).read()
print("commitment matches:", commit in rec)
truth = json.loads(blob)
print("created", truth["created"])
for b, it in sorted(truth["items"].items()): print(f"  {b}: {it}")
rp = os.path.join(D, "ANALYST_REPORT.txt"); rs = os.path.join(D, "ANALYST_REPORT.sha256")
if os.path.exists(rp) and os.path.exists(rs):
    h = hashlib.sha256(open(rp, "rb").read()).hexdigest()
    print("analyst report unchanged since sealing:", h in open(rs).read())
else:
    print("no sealed analyst report found in", D)
