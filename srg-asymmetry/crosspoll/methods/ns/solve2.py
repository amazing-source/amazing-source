#!/usr/bin/env python3
"""Exact consistency test mod p for the NS systems, with a verifiable answer.
Phase 1: sparse elimination of columns of weight <= wmax (no fill-in blow-up), recorded for back-substitution.
Phase 2: dense elimination of the core mod p with float32/float64 BLAS (exact: all partial sums < 2^24 / 2^53).
If consistent, a pseudo-solution L (L(1) = 1) is rebuilt and checked against every original row: a certificate
that no degree-d Nullstellensatz refutation exists over F_p. If inconsistent, a refutation exists."""
import heapq, time
import numpy as np

def phase1(rows, k0, p, wmax=2, nnz_budget=None, fill_cap=400):
    R = {}; B = {}; occ = {}
    for i, r in enumerate(rows):
        d = {}; rhs = 0
        for k, v in r.items():
            v %= p
            if not v: continue
            if k == k0: rhs = (rhs - v) % p
            else: d[k] = (d.get(k, 0) + v) % p
        d = {k: v for k, v in d.items() if v}
        if not d:
            if rhs: return None, "input row 0 = nonzero"
            continue
        R[i] = d; B[i] = rhs
        for k in d: occ.setdefault(k, set()).add(i)
    allcols = set(occ)
    nnz = [sum(len(d) for d in R.values())]
    elim = []  # (k, pivot row dict, rhs)
    heap = [(len(s), k) for k, s in occ.items()]
    heapq.heapify(heap)
    while heap:
        w, k = heapq.heappop(heap)
        s = occ.get(k)
        if s is None: continue
        if len(s) != w:
            heapq.heappush(heap, (len(s), k)); continue
        if w == 0:
            del occ[k]; continue
        if nnz_budget is None:
            if w > wmax: break
        else:
            if nnz[0] > nnz_budget: break
        piv = min(s, key=lambda i: len(R[i]))
        if nnz_budget is not None and (w - 1) * (len(R[piv]) - 1) > fill_cap:
            break
        prow = R.pop(piv); prhs = B.pop(piv)
        nnz[0] -= len(prow)
        for c in prow: occ[c].discard(piv)
        inv = pow(prow[k], p - 2, p)
        for i in list(occ[k]):
            row = R[i]; f = row[k] * inv % p
            for c, v in prow.items():
                nv = (row.get(c, 0) - f * v) % p
                if nv:
                    if c not in row:
                        occ[c].add(i); nnz[0] += 1
                    row[c] = nv
                elif c in row:
                    del row[c]; occ[c].discard(i); nnz[0] -= 1
            B[i] = (B[i] - f * prhs) % p
            if not row:
                if B[i]: return None, "phase 1 row 0 = nonzero"
                del R[i]; del B[i]
        del occ[k]
        elim.append((k, prow, prhs))
        for c in prow:
            if c in occ: heapq.heappush(heap, (len(occ[c]), c))
    return (R, B, occ, elim, allcols), None

def dense_echelon(M, p, panel=256):
    """M: float array (n, c+1) mod p, last column = rhs; reduced in place to row echelon form mod p.
    Exact: entries < p and every GEMM partial sum < 2^24 (float32) or 2^53 (float64).
    Returns (consistent, pivots) with pivots = [(row, col)] in order."""
    n, C = M.shape; c = C - 1
    r = 0; pivots = []; col = 0
    while col < c and r < n:
        J1 = min(col + panel, c)
        P = np.mod(M[r:, col:J1].astype(np.int64), p)
        nr = P.shape[0]; k = 0
        Lfac = np.zeros((nr, J1 - col), dtype=np.int64)
        for j in range(J1 - col):
            if k >= nr: break
            nz = np.nonzero(P[k:, j])[0]
            if nz.size == 0: continue
            q = k + int(nz[0])
            if q != k:
                P[[k, q]] = P[[q, k]]; Lfac[[k, q]] = Lfac[[q, k]]
                M[[r + k, r + q]] = M[[r + q, r + k]]
            iv = pow(int(P[k, j]), p - 2, p)
            f = (P[k + 1:, j] * iv) % p
            Lfac[k + 1:, k] = f
            nzf = np.nonzero(f)[0]
            if nzf.size:
                P[k + 1 + nzf, :] = (P[k + 1 + nzf, :] - np.outer(f[nzf], P[k, :])) % p
            pivots.append((r + k, col + j)); k += 1
        if k:
            L11 = Lfac[:k, :k]
            top = np.mod(M[r:r + k, J1:].astype(np.int64), p)
            for i in range(1, k):
                li = L11[i, :i]; nzi = np.nonzero(li)[0]
                if nzi.size:
                    top[i] = (top[i] - li[nzi] @ top[nzi]) % p
            M[r:r + k, J1:] = top
            M[r:r + k, col:J1] = P[:k]
            L21 = Lfac[k:, :k]
            rows_nz = np.nonzero(L21.any(axis=1))[0]
            topf = top.astype(M.dtype)
            for s in range(0, rows_nz.size, 4096):
                sel = rows_nz[s:s + 4096]
                idx = r + k + sel
                M[idx, J1:] = np.mod(M[idx, J1:] - L21[sel].astype(M.dtype) @ topf, p)
            M[r + k:, col:J1] = 0
            r += k
        col = J1
    consistent = not np.any(np.mod(M[r:, c], p) != 0)
    return consistent, pivots

def solve_core_solution(M, pivots, c, p):
    """Back-substitute the echelon form (pivot rows) for a particular solution with free variables = 0."""
    x = np.zeros(c, dtype=np.int64)
    for (row, col) in reversed(pivots):
        rowv = np.mod(M[row].astype(np.int64), p)
        s = (int(rowv[c]) - int((rowv[col + 1:c] @ x[col + 1:]) % p)) % p
        x[col] = s * pow(int(rowv[col]), p - 2, p) % p
    return x

def solve_and_certify(rows, k0, ncols, p, wmax=2, verbose=True, nnz_budget=None, fill_cap=400):
    t0 = time.time()
    res, err = phase1(rows, k0, p, wmax, nnz_budget, fill_cap)
    if res is None:
        return True, {"stage": err}, None
    R, B, occ, elim, allcols = res
    core_rows = list(R.keys())
    core_cols = sorted(set(c for i in core_rows for c in R[i]))
    if verbose:
        print(f"      phase 1: {len(elim)} eliminated, core {len(core_rows)} x {len(core_cols)} ({time.time()-t0:.0f}s)", flush=True)
    cidx = {c: j for j, c in enumerate(core_cols)}
    nc = len(core_cols)
    xcore = np.zeros(nc, dtype=np.int64)
    if core_rows:
        dt = np.float32 if (p - 1) ** 2 * 256 < 2 ** 24 else np.float64
        M = np.zeros((len(core_rows), nc + 1), dtype=dt)
        for t, i in enumerate(core_rows):
            for cc, v in R[i].items():
                M[t, cidx[cc]] = v
            M[t, nc] = B[i]
        ok, piv = dense_echelon(M, p)
        if verbose:
            print(f"      dense core: rank {len(piv)} ({time.time()-t0:.0f}s)", flush=True)
        if not ok:
            return True, {"stage": "dense core", "core": (len(core_rows), nc)}, None
        xcore = solve_core_solution(M, piv, nc, p)
        del M
    # rebuild L
    L = {k0: 1}
    for j, c in enumerate(core_cols):
        L[c] = int(xcore[j])
    for c in allcols:
        L.setdefault(c, 0)  # free columns (never constrained after phase 1) -> 0
    for (k, prow, prhs) in reversed(elim):
        s = prhs
        for c, v in prow.items():
            if c != k:
                s -= v * L.get(c, 0)
        L[k] = s % p * pow(prow[k], p - 2, p) % p
    # verify every original row
    bad = 0
    for r in rows:
        tot = 0
        for k, v in r.items():
            tot += v * L.get(k, 0)
        if tot % p:
            bad += 1
    info = {"phase1_elim": len(elim), "core": (len(core_rows), nc), "verified_rows": len(rows) - bad,
            "bad_rows": bad, "time": round(time.time() - t0, 1)}
    return False, info, L
