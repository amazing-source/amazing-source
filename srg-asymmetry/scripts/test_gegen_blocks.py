"""End-to-end check of gegen_blocks.py on the 3x3 rook graph, srg(9,4,1,2).

For every projected Gegenbauer block (root of 1..M-2 vertices, both eigenspaces, degrees 1..L) we compute
    B_l[F, G] = sum over labelled root embeddings theta, over vertices u, w outside theta with masks F, G,
                of |u'|^l |w'|^l P_l(<u', w'> / (|u'| |w'|))
directly from real eigenvectors (u' = projection onto span(phi(theta))^perp), and compare it with the block that
gegen_blocks.py builds from induced-subgraph counts, evaluated at the graph's true densities.  The count-based block
is B_l / C(n, t+2), so the two must agree exactly after that factor.  We also check that every type the code forces
to density 0 has density 0 in the graph.
Usage: python3 test_gegen_blocks.py [M] [L]
"""
import itertools
import sys
from math import comb

import numpy as np

import gegen_blocks as gb
import local_counting as lc


def main(M=8, L=6):
    N, n = 2, 9
    V = [(i, j) for i in range(3) for j in range(3)]
    A = np.array([[1.0 if (p != q and (p[0] == q[0] or p[1] == q[1])) else 0.0 for q in V] for p in V])
    adj = [sum(1 << j for j in range(n) if A[i, j]) for i in range(n)]
    types, _ = lc.build_types(M)
    allkeys = [key for m in range(1, M + 1) for key in types[m]]
    nT = len(allkeys)
    pos = {key: i for i, key in enumerate(allkeys)}
    y = np.zeros(nT)
    for m in range(1, M + 1):
        for S in itertools.combinations(range(n), m):
            sub = [sum(1 << b for b, x in enumerate(S) if (adj[u] >> x) & 1) for u in S]
            y[pos[lc.canon(sub, m)[0]]] += 1
        for key in types[m]:
            y[pos[key]] /= comb(n, m)
    ops, zero_types = gb.gegen_ops(N, M, L, types, allkeys, nT, verbose=False, fast=True)
    bad_zero = [j for j in zero_types if y[j] != 0]
    print(f'{len(zero_types)} types forced to density 0; nonzero in the graph: {len(bad_zero)}')
    # flags of each root, in the order the blocks use
    import kernel_blocks as kb
    _, _, blocks = kb.build_kernel_blocks(N, M, plan=[(t, 1) for t in range(1, M - 1)], verbose=False, types=types,
                                          smin=1, counts=True)
    E, _, _ = gb.eig_data(N)
    w_, U = np.linalg.eigh(A)
    worst, nchk, minev = 0.0, 0, 0.0
    for (key, d, S) in ops:
        _, name, l, t, skey = key
        th, f, u1, u2 = E[name]
        X = U[:, np.abs(w_ - th) < 1e-9]
        X = X / np.linalg.norm(X, axis=1, keepdims=True)
        radj = types[t][skey][0]
        flags = blocks[(t, 1, skey)][0]
        fidx = {fl[0][0]: i for i, fl in enumerate(flags)}
        B = np.zeros((d, d))
        for theta in itertools.permutations(range(n), t):
            if any(((adj[theta[i]] >> theta[j]) & 1) != ((radj[i] >> j) & 1) for i in range(t) for j in range(t)):
                continue
            R = X[list(theta)]
            rank = np.linalg.matrix_rank(R, tol=1e-9)
            Q, _ = np.linalg.qr(R.T)
            Q = Q[:, :rank]
            dproj = f - rank
            P = [[float(c) for c in row] for row in gb.gegenbauer(dproj, L)]
            rest = [x for x in range(n) if x not in theta]
            proj = {x: X[x] - Q @ (Q.T @ X[x]) for x in rest}
            mask = {x: sum(1 << i for i, z in enumerate(theta) if (adj[x] >> z) & 1) for x in rest}
            for u in rest:
                for v in rest:
                    nu, nv = np.linalg.norm(proj[u]), np.linalg.norm(proj[v])
                    if nu < 1e-12 or nv < 1e-12:
                        continue
                    c = proj[u] @ proj[v] / (nu * nv)
                    K = (nu * nv) ** l * sum(P[l][j] * c ** j for j in range(len(P[l])))
                    B[fidx[mask[u]], fidx[mask[v]]] += K
        C = (S @ y).reshape(d, d) * comb(n, t + 2)
        scale = max(np.abs(B).max(), np.abs(C).max(), 1.0)
        worst = max(worst, np.abs(B - C).max() / scale)
        minev = min(minev, np.linalg.eigvalsh((B + B.T) / 2).min() / scale)
        nchk += 1
    print(f'{nchk} blocks (orders <= {M}, degrees 1..{L}): max relative difference direct vs counts {worst:.2e}; '
          f'smallest eigenvalue of the direct blocks {minev:.2e}')


if __name__ == '__main__':
    main(*(int(a) for a in sys.argv[1:3]))
