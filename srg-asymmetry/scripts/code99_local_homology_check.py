"""Check the local-homology picture on the real srg(243,22,1,2) (p = 3), the analogue of the 99-graph at p = 7.
Claims (99-graph version: p=7, k=14, eigenvalues 3,-4; BvLS: p=3, k=22, eigenvalues 4,-5):
 (1) at a vertex v, U = span of the star indicators (columns of M) is A2-invariant; V = ker M^T;
 (2) N = (A2 - r I) restricted to V is square-zero mod p   (r = positive eigenvalue; -r ≡ s mod p);
 (3) A2 restricted to V has eigenvalues exactly r and s over R;
 (4) rank_p(N on V) = rank_p(A - r I) - (k + 1)   (so the local rank is the global one minus k+1);
 (5) the homology ker N / im N has the same dimension as the global one, (n-1) - 2 rank_p(A - rI on 1-perp)."""
import sys, numpy as np
sys.path.insert(0, '/home/user/amazing-source/srg-asymmetry/scripts')
from three_seven_243 import bvls
p, k, r, s = 3, 22, 4, -5
A = bvls(); n = len(A)
def rank_mod(M, p):
    M = M.copy() % p; rows, cols = M.shape; rk = 0
    for c in range(cols):
        pv = next((i for i in range(rk, rows) if M[i, c]), None)
        if pv is None: continue
        M[[rk, pv]] = M[[pv, rk]]; M[rk] = M[rk] * pow(int(M[rk, c]), -1, p) % p
        nz = np.nonzero(M[:, c])[0]
        for i in nz:
            if i != rk: M[i] = (M[i] - M[i, c] * M[rk]) % p
        rk += 1
        if rk == rows: break
    return rk
def nullspace_mod(M, p):
    M = M.copy() % p; rows, cols = M.shape; piv = []; rk = 0
    for c in range(cols):
        pv = next((i for i in range(rk, rows) if M[i, c]), None)
        if pv is None: continue
        M[[rk, pv]] = M[[pv, rk]]; M[rk] = M[rk] * pow(int(M[rk, c]), -1, p) % p
        for i in np.nonzero(M[:, c])[0]:
            if i != rk: M[i] = (M[i] - M[i, c] * M[rk]) % p
        piv.append(c); rk += 1
    free = [c for c in range(cols) if c not in piv]; out = np.zeros((len(free), cols), dtype=np.int64)
    for t, fc in enumerate(free):
        out[t, fc] = 1
        for i, c in enumerate(piv): out[t, c] = (-M[i, fc]) % p
    return out
assert (A.sum(1) == k).all()
Nglob = (A - r * np.eye(n, dtype=np.int64)) % p
rglob = rank_mod(Nglob, p)
print(f'global: rank_p(A - rI) = {rglob};  (A-rI)^2 == 2J mod p: {bool(((Nglob @ Nglob - 2) % p == 0).all())}')
v = 0; Nv = [u for u in range(n) if A[v, u]]
D2 = [u for u in range(n) if u != v and not A[v, u]]
idx = {u: i for i, u in enumerate(D2)}
A2 = A[np.ix_(D2, D2)]
M = np.zeros((len(D2), k), dtype=np.int64)
for j, P in enumerate(Nv):
    for u in D2:
        if A[P, u]: M[idx[u], j] = 1
print(f'local: |D2| = {len(D2)}, A2 regular of degree {set(A2.sum(1))}, each D2 vertex in {set(M.sum(1))} stars')
MtM = M.T @ M
print(f'(1) M^T M invertible mod p: {rank_mod(MtM, p) == k};  U A2-invariant (rank [M | A2 M] = rank M): '
      f'{rank_mod(np.hstack([M, A2 @ M]), p) == rank_mod(M, p)}')
BV = nullspace_mod(M.T, p).T            # columns: basis of V = ker M^T (mod p)
NV = ((A2 - r * np.eye(len(D2), dtype=np.int64)) @ BV) % p
print(f'(2) dim V = {BV.shape[1]};  N maps V into V: {bool(((M.T @ NV) % p == 0).all())};  N^2 = 0 on V: '
      f'{bool((((A2 - r * np.eye(len(D2), dtype=np.int64)) @ NV) % p == 0).all())}')
# (3) real spectrum of A2 on V (orthogonal complement of col(M) over R)
Q, _ = np.linalg.qr(M.astype(float)); Pp = np.eye(len(D2)) - Q @ Q.T
w = np.linalg.eigvalsh(Pp @ A2.astype(float) @ Pp)
vals = np.round(w, 6); u_, c_ = np.unique(vals, return_counts=True)
print('(3) eigenvalues of A2 compressed to V (with the 22 zeros of U):', dict(zip(u_.tolist(), c_.tolist())))
mloc = rank_mod(NV, p)
print(f'(4) local rank m = rank_p(N on V) = {mloc};  global rank - (k+1) = {rglob - (k + 1)}')
# (5) homology dims: local dim V - 2m; global: on 1-perp
ones = np.ones((1, n), dtype=np.int64)
B1 = nullspace_mod(ones, p).T
r1 = rank_mod((Nglob @ B1) % p, p)
print(f'(5) local homology dim = {BV.shape[1] - 2 * mloc};  global homology dim (on 1-perp) = {(n - 1) - 2 * r1}  (rank on 1-perp {r1})')
