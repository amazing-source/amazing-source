#!/usr/bin/env python3
"""Symmetric degree-d NS over F_p on the frame system, m in a list, d in a list."""
import sys, time
sys.path.insert(0, sys.argv[1])
from frame_ns import Frame, build_system, refutes

ms = [int(x) for x in sys.argv[2].split(',')]
ds = [int(x) for x in sys.argv[3].split(',')]
ps = [int(x) for x in sys.argv[4].split(',')]
for m in ms:
    F = Frame(m)
    order = 2 ** m
    for i in range(2, m + 1):
        order *= i
    for d in ds:
        rows, keyidx, keydeg, k0 = build_system(F, d)
        for p in ps:
            if order % p == 0:
                print(f"    p={p}: skipped (divides |B_{m}| = {order})", flush=True)
                continue
            t1 = time.time()
            r, rk = refutes(rows, keydeg, k0, p)
            print(f"    p={p}: refutation={r} rank={rk}/{len(keydeg)} ({time.time()-t1:.1f}s)", flush=True)
