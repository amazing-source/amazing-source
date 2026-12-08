#!/usr/bin/env python3
"""Degree-bounded polynomial calculus over F_p (no symmetry) for small frames.
Closure of the axioms under linear combination and multiplication by a variable, keeping degree <= d
(Boolean: monomials are sets). Refutation iff the constant 1 enters the closure."""
import sys, time
sys.path.insert(0, sys.argv[1])
from frame_ns import Frame

def axioms(F):
    out = []
    for w in range(F.n2):
        for dpt in range(F.P):
            row = {}
            for u in F.containing[dpt]:
                if u != w:
                    row[(F.x(u, w),)] = row.get((F.x(u, w),), 0) + 1
            row[()] = row.get((), 0) - F.c_L(w, dpt)
            out.append(row)
    for a in range(F.n2):
        for b in range(a + 1, F.n2):
            row = {}
            for s in range(F.n2):
                if s in (a, b): continue
                mono = tuple(sorted({F.x(a, s), F.x(s, b)}))
                row[mono] = row.get(mono, 0) + 1
            row[(F.x(a, b),)] = row.get((F.x(a, b),), 0) + 1
            row[()] = row.get((), 0) + F.inter(a, b) - 2
            out.append(row)
    return out

def okey(mono):
    return (len(mono), mono)

def pc(F, d, p, verbose=True):
    basis = {}  # lead monomial -> row (dict mono->coef), lead coeff 1
    queue = []
    def insert(row):
        row = {k: v % p for k, v in row.items() if v % p}
        while row:
            lead = max(row, key=okey)
            b = basis.get(lead)
            if b is None:
                inv = pow(row[lead], p - 2, p)
                row = {k: v * inv % p for k, v in row.items()}
                basis[lead] = row
                return lead
            f = row[lead]
            for k, v in b.items():
                nv = (row.get(k, 0) - f * v) % p
                if nv: row[k] = nv
                else: row.pop(k, None)
        return None
    for r in axioms(F):
        lead = insert(r)
        if lead is not None and len(lead) <= d - 1:
            queue.append(lead)
    t0 = time.time(); done = 0
    while queue:
        if () in basis:
            break
        lead = queue.pop()
        g = basis[lead]
        for xv in range(F.nvar):
            h = {}
            for mono, c in g.items():
                nm = mono if xv in mono else tuple(sorted(mono + (xv,)))
                h[nm] = (h.get(nm, 0) + c) % p
            if max((len(k) for k in h), default=0) > d:
                continue
            nl = insert(h)
            if nl is not None and len(nl) <= d - 1:
                queue.append(nl)
        done += 1
        if verbose and done % 500 == 0:
            print(f"    processed {done}, queue {len(queue)}, dim {len(basis)}, {time.time()-t0:.0f}s", flush=True)
    return () in basis, len(basis)

if __name__ == "__main__":
    m = int(sys.argv[2]); ds = [int(x) for x in sys.argv[3].split(',')]; ps = [int(x) for x in sys.argv[4].split(',')]
    F = Frame(m)
    for d in ds:
        for p in ps:
            t0 = time.time()
            r, dim = pc(F, d, p)
            print(f"PC m={m} d={d} p={p}: refutation={r} dim={dim} ({time.time()-t0:.1f}s)", flush=True)
