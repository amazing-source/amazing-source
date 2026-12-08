#!/usr/bin/env python3
"""Check a published pseudo-solution certificate from scratch.

usage: python3 -I check_pseudo.py certs/pseudo_m7_d3_p11.json.gz

The file names a system mM_dD and a prime p. This script rebuilds the B_m-symmetric degree-D
Nullstellensatz system of the frame with frame_ns.build_system (deterministic column order),
then checks with exact integer arithmetic that L(1) = 1 and that every row vanishes mod p.
If both hold, no degree-D Nullstellensatz refutation mod p exists for that frame (p does not
divide |B_m| = 2^m m!, so averaging over B_m loses nothing)."""
import sys, os, gzip, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from frame_ns import Frame, build_system

cert = json.load(gzip.open(sys.argv[1], "rt"))
name, p = cert["system"], cert["p"]
m, d = (int(s[1:]) for s in name.split("_"))
order = 2 ** m * math.factorial(m)
assert order % p != 0, "p divides |B_m|: symmetric reduction not valid"
rows, keyidx, keydeg, k0 = build_system(Frame(m), d, verbose=False)
vals = cert["values"]
assert len(keydeg) == cert["n_columns"] == len(vals), "column count differs from the rebuilt system"
assert k0 == cert["constant_column"]
assert vals[k0] % p == 1, "L(1) is not 1"
bad = sum(1 for r in rows if sum(c * vals[k] for k, c in r.items()) % p)
nz = sum(1 for v in vals if v % p)
print(f"{name} mod {p}: L(1) = 1; {len(rows)} rows rebuilt, {bad} violated; "
      f"{nz} of {len(vals)} orbit values nonzero")
print("CERTIFIED: no degree-%d refutation mod %d" % (d, p) if bad == 0 else "FAILED")
sys.exit(0 if bad == 0 else 1)
