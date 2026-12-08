#!/usr/bin/env python3
"""Symmetric degree-d NS over F_p on the frame system; systems cached to disk; structured elimination.
usage: run2.py CODE_DIR CACHE_DIR m-list d-list p-list"""
import sys, time, os, pickle
sys.path.insert(0, sys.argv[1])
from frame_ns import Frame, build_system
from solve import inconsistent

cache = sys.argv[2]
ms = [int(x) for x in sys.argv[3].split(',')]
ds = [int(x) for x in sys.argv[4].split(',')]
ps = [int(x) for x in sys.argv[5].split(',')]
for m in ms:
    F = Frame(m)
    order = 2 ** m
    for i in range(2, m + 1):
        order *= i
    for d in ds:
        fn = os.path.join(cache, f"sys_m{m}_d{d}.pkl")
        if os.path.exists(fn):
            with open(fn, "rb") as fh:
                rows, keydeg, k0 = pickle.load(fh)
            print(f"  m={m} d={d}: loaded {len(rows)} rows, {len(keydeg)} unknowns", flush=True)
        else:
            rows, keyidx, keydeg, k0 = build_system(F, d)
            with open(fn + ".tmp", "wb") as fh:
                pickle.dump((rows, keydeg, k0), fh)
            os.replace(fn + ".tmp", fn)
        for p in ps:
            if order % p == 0:
                print(f"    p={p}: skipped (divides |B_{m}| = {order})", flush=True)
                continue
            t1 = time.time()
            r, info = inconsistent(rows, k0, p, verbose=True)
            print(f"    p={p}: refutation={r} {info} ({time.time()-t1:.1f}s)", flush=True)
