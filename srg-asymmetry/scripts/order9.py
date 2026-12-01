"""Order-9 local counting for srg(2N^2+1, 2N, 1, 2) in floating point, by rank-revealing QR.

The order-9 extension identities read A9 y9 = B9 (1, p), where y9 are the 5311 order-9 densities and p the 9
free parameters of the exact order-8 solution (local_counting.py).  QR with column pivoting of the
row-normalised A9 gives:
  - rank(A9) and a parametrisation y9 = Y0 (1, p) + K q (q = new free parameters);
  - the consistency conditions: the part of B9 (1, p) outside range(A9) must vanish, which are linear
    conditions on the order-8 parameters p themselves.
Usage: python3 order9.py N [out.npz]
"""
import sys, time
import numpy as np
import scipy.linalg as sla
from scipy.optimize import linprog
from math import comb
import local_counting as lc
import flag_sdp as fs


def main(N, out=None):
    t0 = time.time()
    n, k = 2 * N * N + 1, 2 * N
    types8, allkeys8, idx8, const8, lin8, q6, pr, _, _ = fs.affine_maps(N, 8)
    F = lin8.shape[1]
    types, ext = lc.build_types(9)
    keys9 = list(types[9]); i9 = {key: i for i, key in enumerate(keys9)}
    m = 9
    rowsA = []; rowsB = []
    for key, (adj, aut) in types[8].items():
        lst = ext[key]; base = m * aut
        j8 = idx8[key]
        yH = np.concatenate(([const8[j8]], lin8[j8]))           # y_H as affine function of (1, p)
        conds = [(lambda A: True, 1.0)]
        for s in range(8):
            deg = bin(adj[s]).count('1')
            conds.append((lambda A, s=s: (A >> s) & 1, (k - deg) / (n - m + 1)))
        for s in range(8):
            for t in range(s + 1, 8):
                cn = bin(adj[s] & adj[t]).count('1'); c = 1 if (adj[s] >> t) & 1 else 2
                conds.append((lambda A, s=s, t=t: (A >> s) & 1 and (A >> t) & 1, (c - cn) / (n - m + 1)))
        for cond, fac in conds:
            row = np.zeros(len(keys9))
            for A, k2 in lst:
                if cond(A):
                    row[i9[k2]] += types[9][k2][1]
            rowsA.append(row); rowsB.append(base * fac * yH)
    A = np.array(rowsA); B = np.array(rowsB)
    sc = np.maximum(np.abs(A).max(1), np.abs(B).max(1)); sc[sc == 0] = 1
    A /= sc[:, None]; B /= sc[:, None]
    print(f'N = {N}: level 9 has {A.shape[0]} identities in {A.shape[1]} unknowns ({time.time() - t0:.0f}s)', flush=True)
    Q, R, piv = sla.qr(A, mode='economic', pivoting=True)
    d = np.abs(np.diag(R))
    ratios = d / d[0]
    # report the spectrum of |R_ii| around any gap
    order = np.argsort(-ratios)
    logs = np.log10(np.maximum(ratios, 1e-300))
    gaps = logs[:-1] - logs[1:]
    g = int(np.argmax(gaps))
    print(f'  |R_ii|/|R_00|: largest drop between index {g} ({ratios[g]:.2e}) and {g + 1} ({ratios[g + 1]:.2e})',
          flush=True)
    for tol in (1e-8, 1e-10, 1e-12):
        print(f'  rank at tolerance {tol:g}: {(ratios > tol).sum()}', flush=True)
    r = int((ratios > 1e-10).sum())
    Q1 = Q[:, :r]
    Bres = B - Q1 @ (Q1.T @ B)
    sv = np.linalg.svd(Bres, compute_uv=False)
    print(f'  consistency map (part of B9 outside range A9), singular values: {np.array2string(sv, precision=3)}',
          flush=True)
    # parametrisation: y9[piv[:r]] = R11^{-1} (Q1^T B (1,p) - R12 y9[piv[r:]])
    R11 = R[:r, :r]; R12 = R[:r, r:]
    Y0 = sla.solve_triangular(R11, Q1.T @ B)                 # r x (1+F)
    K = -sla.solve_triangular(R11, R12)                      # r x (n9 - r)
    print(f'  new free parameters at order 9: {A.shape[1] - r} ({time.time() - t0:.0f}s)', flush=True)
    if out:
        np.savez(out, piv=piv, r=r, Y0=Y0, K=K, Bres=Bres, sv=sv, keys9=np.array([repr(x) for x in keys9]))
    return dict(A=A, B=B, piv=piv, r=r, Y0=Y0, K=K, Bres=Bres, sv=sv, keys9=keys9, types=types,
                const8=const8, lin8=lin8, idx8=idx8, q6=q6, n=n)


if __name__ == '__main__':
    main(int(sys.argv[1]), sys.argv[2] if len(sys.argv) > 2 else None)
