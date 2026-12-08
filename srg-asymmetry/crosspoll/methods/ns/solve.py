#!/usr/bin/env python3
"""Consistency of a sparse linear system mod p, by structured elimination (singleton removal) plus greedy
Markowitz pivoting. Rows are dicts {column: coefficient}; column k0 is the constant monomial, moved to the
right-hand side with L(k0) = 1. Returns True iff the system is inconsistent, i.e. a Nullstellensatz
refutation exists (1 lies in the row space)."""
import heapq, time

def inconsistent(rows, k0, p, verbose=False):
    R = {}      # row id -> dict col -> val (non-constant columns)
    B = {}      # row id -> rhs
    occ = {}    # col -> set of row ids
    for i, r in enumerate(rows):
        d = {}
        rhs = 0
        for k, v in r.items():
            v %= p
            if not v:
                continue
            if k == k0:
                rhs = (rhs - v) % p
            else:
                d[k] = v
        if not d:
            if rhs:
                return True, {"stage": "input"}
            continue
        R[i] = d; B[i] = rhs
        for k in d:
            occ.setdefault(k, set()).add(i)
    n_in_rows, n_in_cols = len(R), len(occ)
    heap = [(len(s), k) for k, s in occ.items()]
    heapq.heapify(heap)
    t0 = time.time(); steps = 0
    while heap:
        w, k = heapq.heappop(heap)
        s = occ.get(k)
        if s is None:
            continue
        if len(s) != w:
            heapq.heappush(heap, (len(s), k))
            continue
        if w == 0:
            del occ[k]
            continue
        # pivot row: shortest row containing k
        piv = min(s, key=lambda i: len(R[i]))
        prow = R.pop(piv); prhs = B.pop(piv)
        for c in prow:
            occ[c].discard(piv)
        inv = pow(prow[k], p - 2, p)
        others = list(occ[k])
        for i in others:
            row = R[i]
            f = row[k] * inv % p
            for c, v in prow.items():
                nv = (row.get(c, 0) - f * v) % p
                if nv:
                    if c not in row:
                        occ[c].add(i)
                    row[c] = nv
                elif c in row:
                    del row[c]
                    occ[c].discard(i)
            B[i] = (B[i] - f * prhs) % p
            if not row:
                if B[i]:
                    return True, {"stage": "core", "steps": steps}
                del R[i]; del B[i]
        del occ[k]
        for c in prow:
            if c in occ:
                heapq.heappush(heap, (len(occ[c]), c))
        steps += 1
        if verbose and steps % 5000 == 0:
            print(f"      steps {steps}, rows left {len(R)}, cols left {len(occ)}, {time.time()-t0:.0f}s", flush=True)
    return False, {"rows": n_in_rows, "cols": n_in_cols, "steps": steps}
