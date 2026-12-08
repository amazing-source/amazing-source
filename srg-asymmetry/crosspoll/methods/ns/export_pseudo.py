#!/usr/bin/env python3
"""Write a pseudo-solution found by run3.py as a compressed JSON certificate.
usage: python3 -I export_pseudo.py DIR name p OUT.json.gz   (name like m7_d3)
Check the result with check_pseudo.py, which rebuilds the system independently."""
import sys, pickle, json, gzip

D, name, p, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
rows, keydeg, k0 = pickle.load(open(f"{D}/cache/sys_{name}.pkl", "rb"))
L = pickle.load(open(f"{D}/cache/pseudo_{name}_p{p}.pkl", "rb"))
cert = {"system": name, "p": p, "constant_column": k0, "n_columns": len(keydeg),
        "note": "B_m-invariant pseudo-solution: value of L on each orbit column, column order as produced by "
                "frame_ns.build_system (deterministic). L(1)=1 and every row of the degree-d system vanishes mod p.",
        "values": [int(L.get(k, 0)) % p for k in range(len(keydeg))]}
with gzip.open(out, "wt") as fh:
    json.dump(cert, fh)
print("wrote", out)
