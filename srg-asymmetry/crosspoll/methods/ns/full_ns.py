#!/usr/bin/env python3
"""Non-symmetric degree-d NS over F_p for small m: all monomials, all products. Validates the symmetric reduction."""
import sys, itertools, time
sys.path.insert(0, sys.argv[1])
from frame_ns import Frame, refutes

def full_system(F, d):
    keyidx = {}; keydeg = []
    def K(S):
        S = tuple(sorted(set(S)))
        k = keyidx.get(S)
        if k is None:
            k = len(keydeg); keyidx[S] = k; keydeg.append(len(S))
        return k
    mons = [()]
    for k in range(1, d):
        mons.extend(itertools.combinations(range(F.nvar), k))
    rows = []
    for w in range(F.n2):
        for dpt in range(F.P):
            c = F.c_L(w, dpt); us = [u for u in F.containing[dpt] if u != w]
            for t in mons:
                if len(t) > d - 1: continue
                row = {}
                for u in us:
                    kk = K(t + (F.x(u, w),)); row[kk] = row.get(kk, 0) + 1
                kk = K(t); row[kk] = row.get(kk, 0) - c
                rows.append(row)
    if d >= 2:
        for a in range(F.n2):
            for b in range(a + 1, F.n2):
                const = F.inter(a, b) - 2
                for t in mons:
                    if len(t) > d - 2: continue
                    row = {}
                    for s in range(F.n2):
                        if s in (a, b): continue
                        kk = K(t + (F.x(a, s), F.x(s, b))); row[kk] = row.get(kk, 0) + 1
                    kk = K(t + (F.x(a, b),)); row[kk] = row.get(kk, 0) + 1
                    kk = K(t); row[kk] = row.get(kk, 0) + const
                    rows.append(row)
    return rows, keydeg, K(())

if __name__ == "__main__":
    m = int(sys.argv[2]); d = int(sys.argv[3]); ps = [int(x) for x in sys.argv[4].split(',')]
    F = Frame(m)
    t0 = time.time()
    rows, keydeg, k0 = full_system(F, d)
    print(f"full m={m} d={d}: rows {len(rows)} unknowns {len(keydeg)} ({time.time()-t0:.1f}s)", flush=True)
    for p in ps:
        t1 = time.time()
        r, rk = refutes(rows, keydeg, k0, p)
        print(f"  p={p}: refutation={r} rank={rk} ({time.time()-t1:.1f}s)", flush=True)
