"""Projected Gegenbauer (multipoint spherical) blocks for the local-counting SDP of srg(2N^2+1, 2N, 1, 2).

The method of arXiv:2609.37901 (multipoint spherical SDP bounds) and arXiv:2610.20259 (Gegenbauer positivity with
SRG counting), added to the order-M flag / spectral SDP of TWIST99.md.

For an eigenvalue e (multiplicity f) the vertices have unit vectors phi(u) with <phi(u), phi(w)> = 1, u1, u2 for
u = w, u ~ w, u !~ w.  Fix a root theta (t labelled vertices) and project the vectors of the other vertices onto
span(phi(theta))^perp, of dimension f - rank.  For an extension vertex with adjacency mask F to the root, the
projection depends only on F:  |u'|^2 = 1 - c_F^T G^-1 c_F  and  <u', w'> = <phi(u), phi(w)> - c_F^T G^-1 c_G,
where c_F holds the inner products with a basis of the root vectors and G is their Gram matrix.  For every degree
l >= 1 the kernel
        K_l(u, w) = |u'|^l |w'|^l P_l^(f - rank)(<u', w'> / (|u'| |w'|))
is positive semidefinite (P_l^(d) = Gegenbauer polynomial of S^(d-1), P_l(1) = 1), so for every root type
        B_l[F, G] = sum over root embeddings, sum over u of mask F, w of mask G, of K_l(u, w)   is PSD.
K_l depends only on (F, G) and on whether u = w, u ~ w or u !~ w, so B_l is a fixed combination of the pair counts
that kernel_blocks.py builds (counts=True, s = 1).  Everything here is exact rational arithmetic up to the final
conversion of the kernel values.

If the root vectors are linearly dependent, a mask whose inner products violate the dependency (or whose projected
norm is negative) cannot occur in a real graph, so every type containing that configuration has density 0.

Usage:
    python3 gegen_blocks.py check N            # projection formula vs. real eigenvectors of the 3x3 grid (N = 2)
    python3 gegen_blocks.py sdp N M L [base] [rounds]
    python3 gegen_blocks.py sdp9 N order9_exact.pkl L [std|spec|none] [rounds]   # order 9 (57 parameters)
        base = std | spec | all  (standard flag blocks, + linear spectral blocks, + tensor kernels), each with and
        without the Gegenbauer blocks of degrees 1..L for both eigenvalues.
"""
import itertools
import sys
import time
from fractions import Fraction as Fr
from math import comb, isqrt

import numpy as np
import scipy.sparse as sp

import local_counting as lc
import kernel_blocks as kb


def gegenbauer(d, L):
    """Normalized Gegenbauer polynomials of S^(d-1) (P_l(1) = 1) as exact coefficient lists, degrees 0..L."""
    P = [[Fr(1)], [Fr(0), Fr(1)]]
    for l in range(1, L):
        a = [Fr(0)] + [c * (2 * l + d - 2) for c in P[l]]
        b = P[l - 1] + [Fr(0)] * (len(a) - len(P[l - 1]))
        P.append([(x - l * y) / (l + d - 2) for x, y in zip(a, b)])
    return P


def eig_data(N):
    n, k = 2 * N * N + 1, 2 * N
    rt = isqrt(8 * N - 7)
    assert rt * rt == 8 * N - 7
    r, s = (-1 + rt) // 2, (-1 - rt) // 2
    g = (k + r * (n - 1)) // (r - s)          # multiplicity of s
    f = n - 1 - g                             # multiplicity of r
    out = {}
    for name, th, mult in (('r', r, f), ('s', s, g)):
        out[name] = (th, mult, Fr(th, k), Fr(-1 - th, n - k - 1))
    return out, n, k


def _det(M):
    M = [row[:] for row in M]
    n, s = len(M), Fr(1)
    for c in range(n):
        p = next((i for i in range(c, n) if M[i][c] != 0), None)
        if p is None:
            return Fr(0)
        if p != c:
            M[c], M[p] = M[p], M[c]
            s = -s
        s *= M[c][c]
        for i in range(c + 1, n):
            f = M[i][c] / M[c][c]
            if f:
                M[i] = [x - f * y for x, y in zip(M[i], M[c])]
    return s


def _inv(M):
    m = len(M)
    A = [list(row) + [Fr(int(i == j)) for j in range(m)] for i, row in enumerate(M)]
    for c in range(m):
        p = next(i for i in range(c, m) if A[i][c] != 0)
        A[c], A[p] = A[p], A[c]
        pv = A[c][c]
        A[c] = [x / pv for x in A[c]]
        for i in range(m):
            if i != c and A[i][c] != 0:
                f = A[i][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[c])]
    return [row[m:] for row in A]


class Root:
    """Projection data of a root (adjacency bitmasks radj on t vertices) in one eigenspace."""

    def __init__(self, radj, t, u1, u2):
        self.t, self.u1, self.u2 = t, u1, u2
        G = [[Fr(1) if i == j else (u1 if (radj[i] >> j) & 1 else u2) for j in range(t)] for i in range(t)]
        B = []
        for i in range(t):
            if _det([[G[a][b] for b in B + [i]] for a in B + [i]]) != 0:
                B.append(i)
        self.B, self.rank = B, len(B)
        self.Gi = _inv([[G[a][b] for b in B] for a in B]) if B else []
        # phi(theta_j) = sum_b coef[j][b] phi(theta_b) for j outside the basis
        self.coef = {}
        for j in range(t):
            if j not in B:
                cj = [G[b][j] for b in B]
                self.coef[j] = [sum(self.Gi[a][b] * cj[b] for b in range(len(B))) for a in range(len(B))]

    def c(self, F):
        return [self.u1 if (F >> i) & 1 else self.u2 for i in range(self.t)]

    def possible(self, F):
        """(ok, projected norm): ok is False if the mask violates a dependency or has negative norm."""
        c = self.c(F)
        cB = [c[b] for b in self.B]
        for j, cf in self.coef.items():
            if c[j] != sum(cf[a] * cB[a] for a in range(len(cB))):
                return False, None
        nrm = 1 - self.q(cB, cB)
        return nrm >= 0, nrm

    def q(self, x, y):
        m = len(self.B)
        return sum(x[a] * self.Gi[a][b] * y[b] for a in range(m) for b in range(m))

    def cross(self, F, G):
        cF, cG = self.c(F), self.c(G)
        return self.q([cF[b] for b in self.B], [cG[b] for b in self.B])


def gegen_ops(N, M, L, types_b, allkeys, nT, verbose=True, fast=False):
    """Return (ops, zero_types): block operators in the sdp_core format, and type indices forced to density 0.
    fast=True evaluates the kernel values in floating point, vectorized (the possibility checks stay exact)."""
    E, n, k = eig_data(N)
    order = np.array([key[0] for key in allkeys])
    plan = [(t, 1) for t in range(1, M - 1)]
    t0 = time.time()
    _, _, blocks = kb.build_kernel_blocks(N, M, plan=plan, verbose=False, types=types_b, smin=1, counts=True)
    if verbose:
        print(f'  pair counts for {len(blocks)} roots ({time.time() - t0:.0f}s)', flush=True)
    ops, zero_types, info = [], set(), []
    for name, (th, f, u1, u2) in E.items():
        nb = nimp = ndep = 0
        for (t, s, skey), (flags, a, b, T, V) in blocks.items():
            radj = types_b[t][skey][0]
            R = Root(radj, t, u1, u2)
            d_proj = f - R.rank
            if R.rank < t:
                ndep += 1
            masks = []
            for fl in flags:
                assert fl[1] == () and len(fl[0]) == 1, fl
                masks.append(fl[0][0])
            poss = [R.possible(F) for F in masks]
            bad = [i for i, (ok, _) in enumerate(poss) if not ok]
            if bad:
                badset = set(bad)
                for i in range(len(a)):
                    if a[i] in badset or b[i] in badset:
                        zero_types.add(int(T[i]))
                nimp += len(bad)
            if d_proj < 2:
                continue
            P = gegenbauer(d_proj, L)
            dsz = len(flags)
            if fast:
                zf = np.array([comb(n, int(order[j])) / comb(n, t + 2) for j in T])
                okv = np.array([p[0] for p in poss])
                nrmv = np.array([float(p[1]) if p[0] else 0.0 for p in poss])
                if R.B:
                    CB = np.array([[float(R.c(F)[bb]) for bb in R.B] for F in masks])
                    Gif = np.array([[float(x) for x in row] for row in R.Gi])
                    W0m = CB @ Gif @ CB.T
                else:
                    W0m = np.zeros((dsz, dsz))
                ai, bi = a.astype(np.int64), b.astype(np.int64)
                w0r, n2r = W0m[ai, bi], nrmv[ai] * nrmv[bi]
                valid = (okv[ai] & okv[bi]).astype(float)
                Pf = [[float(c) for c in Pl] for Pl in P]
                for l in range(1, L + 1):
                    Ks = []
                    for tr in (1.0, float(u1), float(u2)):
                        w = tr - w0r
                        Ks.append(sum(Pf[l][j] * w ** j * n2r ** ((l - j) // 2) for j in range(l % 2, l + 1, 2)))
                    vals = (V[:, 0] * Ks[0] + V[:, 1] * Ks[1] + V[:, 2] * Ks[2]) * valid * zf
                    S = sp.csr_matrix((vals, (ai * dsz + bi, T)), shape=(dsz * dsz, nT))
                    S = (S + sp.csr_matrix((vals, (bi * dsz + ai, T)), shape=(dsz * dsz, nT))) * 0.5
                    S.eliminate_zeros()
                    if S.nnz:
                        ops.append((('gegen', name, l, t, skey), dsz, S))
                        nb += 1
                continue
            nrm = [p[1] if p[0] else Fr(0) for p in poss]
            W0 = {}
            for i in range(len(a)):
                key = (int(a[i]), int(b[i]))
                if key not in W0:
                    W0[key] = R.cross(masks[key[0]], masks[key[1]]) if (poss[key[0]][0] and poss[key[1]][0]) else None
            zf = np.array([comb(n, int(order[j])) / comb(n, t + 2) for j in T])
            for l in range(1, L + 1):
                Kc = {}
                for key, w0 in W0.items():
                    if w0 is None:
                        Kc[key] = (0.0, 0.0, 0.0)
                        continue
                    N2 = nrm[key[0]] * nrm[key[1]]
                    vals = []
                    for tr in (Fr(1), u1, u2):
                        w = tr - w0
                        vals.append(float(sum(P[l][j] * w ** j * N2 ** ((l - j) // 2) for j in range(l % 2, l + 1, 2))))
                    Kc[key] = tuple(vals)
                wv = np.array([V[i, 0] * Kc[(int(a[i]), int(b[i]))][0] + V[i, 1] * Kc[(int(a[i]), int(b[i]))][1]
                               + V[i, 2] * Kc[(int(a[i]), int(b[i]))][2] for i in range(len(a))])
                vals = wv * zf
                S = sp.csr_matrix((vals, (a.astype(np.int64) * dsz + b, T)), shape=(dsz * dsz, nT))
                S = (S + sp.csr_matrix((vals, (b.astype(np.int64) * dsz + a, T)), shape=(dsz * dsz, nT))) * 0.5
                S.eliminate_zeros()
                if S.nnz:
                    ops.append((('gegen', name, l, t, skey), dsz, S))
                    nb += 1
        info.append(f'{name}: eigenvalue {th}, dimension {f}: {nb} blocks, {ndep} dependent roots, '
                    f'{nimp} impossible flags')
    if verbose:
        for line in info:
            print('  ' + line, flush=True)
        print(f'  {len(zero_types)} types forced to density 0 by impossible flags ({time.time() - t0:.0f}s)', flush=True)
    return ops, sorted(zero_types)


def check(N):
    """Compare the projection formulas with real eigenvectors (3x3 rook graph for N = 2)."""
    assert N == 2, 'brute-force check implemented for the 3x3 grid'
    V = [(i, j) for i in range(3) for j in range(3)]
    A = np.array([[1.0 if (p != q and (p[0] == q[0] or p[1] == q[1])) else 0.0 for q in V] for p in V])
    E, n, k = eig_data(N)
    w, U = np.linalg.eigh(A)
    worst = 0.0
    for name, (th, f, u1, u2) in E.items():
        X = U[:, np.abs(w - th) < 1e-9]
        X = X / np.linalg.norm(X, axis=1, keepdims=True)
        adj = [sum(1 << j for j in range(9) if A[i, j]) for i in range(9)]
        for t in (1, 2, 3):
            for theta in itertools.permutations(range(9), t):
                radj = [sum(1 << b for b, y in enumerate(theta) if (adj[x] >> y) & 1) for x in theta]
                R = Root(radj, t, u1, u2)
                Q, _ = np.linalg.qr(X[list(theta)].T)
                Q = Q[:, :np.linalg.matrix_rank(X[list(theta)])]
                rest = [x for x in range(9) if x not in theta]
                proj = {x: X[x] - Q @ (Q.T @ X[x]) for x in rest}
                mask = {x: sum(1 << i for i, y in enumerate(theta) if (adj[x] >> y) & 1) for x in rest}
                for x in rest:
                    ok, nrm = R.possible(mask[x])
                    assert ok, (theta, x)
                    worst = max(worst, abs(float(nrm) - proj[x] @ proj[x]))
                    for y in rest:
                        if y != x:
                            tr = u1 if (adj[x] >> y) & 1 else u2
                            worst = max(worst, abs(float(tr - R.cross(mask[x], mask[y])) - proj[x] @ proj[y]))
    print(f'projection formulas vs eigenvectors of the 3x3 grid: max difference {worst:.2e}')


def sdp(N, M, L, base='spec', rounds=300):
    import flag_sdp as fs
    import order9_sdp as o9
    import spectral_blocks as sb
    import sdp_core as core
    types, allkeys8, idx8, const8, lin8, q6, pr, n, k = fs.affine_maps(N, M)
    types_b, allkeys, blocks = o9.build_blocks(M, verbose=False)
    pos = {key: i for i, key in enumerate(allkeys)}
    nT = len(allkeys)
    Y = np.zeros((nT, 1 + lin8.shape[1]))
    for j, key in enumerate(allkeys8):
        Y[pos[key], 0] = const8[j]
        Y[pos[key], 1:] = lin8[j]
    order = np.array([key[0] for key in allkeys])
    ops = core.make_ops(blocks, n, order, nT, None, 'std')
    if base in ('spec', 'all'):
        _, _, sblocks = sb.build_spectral(M, verbose=False, types=types_b)
        for which in 'rs':
            u1, u2 = sb.cos_pair(N, which)
            ops += core.make_ops(sblocks, n, order, nT, None, ('spec', u1, u2))
    if base == 'all':
        _, _, kblocks = kb.build_kernel_blocks(N, M, verbose=False, types=types_b, smin=2)
        ops += kb.kernel_ops(kblocks, n, order, nT, which=[x for x in kb.KERNELS if sum(x) >= 2])
    gops, zero_types = gegen_ops(N, M, L, types_b, allkeys, nT)
    Yu, lo, span = core.box_rescale(Y)
    extra_A = extra_b = None
    if zero_types:
        rows = []
        for j in zero_types:
            row = Yu[j]
            nr = np.abs(row).max()
            if nr > 0:
                rows.append(row / nr)
        if rows:
            R = np.array(rows)
            extra_A, extra_b = R[:, 1:], -R[:, 0]          # y_j <= 0 (with y_j >= 0: y_j = 0)
    print(f'N = {N}, order {M}, base {base}: {len(ops)} base operators, {len(gops)} Gegenbauer operators', flush=True)
    out = {}
    for label, oo, eA, eb in (('base', ops, None, None), ('base + Gegenbauer', ops + gops, extra_A, extra_b)):
        res = core.cutting_plane(Yu, pos[q6], n, oo, rounds=rounds, extra_A=eA, extra_b=eb, verbose=False)
        out[label] = {kk: v[:2] for kk, v in res.items()}
        print(f'  {label}: {out[label]}', flush=True)
    return out


def zero_rows(Yu, zero_types):
    rows = []
    for j in zero_types:
        nr = np.abs(Yu[j]).max()
        if nr > 0:
            rows.append(Yu[j] / nr)
    if not rows:
        return None, None
    R = np.array(rows)
    return R[:, 1:], -R[:, 0]


def sdp9(N, pkl, L, rounds=300, base8='spec', fast=True):
    """Order 9: all 6534 frequencies of order <= 9 affine in 57 parameters (order9_exact.py), y >= 0, optionally the
    order-8 standard (+ spectral) blocks, and the Gegenbauer blocks for roots of up to 7 vertices."""
    import certify_lp9 as c9
    import order9_sdp as o9
    import spectral_blocks as sb
    import sdp_core as core
    t0 = time.time()
    keys, rows, P, jq, n = c9.exact_param(N, pkl)
    nT = len(keys)
    Y = np.array([[float(c0)] + [float(x) for x in co] for c0, co in rows])
    types9, _ = lc.build_types(9)
    assert [key for m in range(1, 10) for key in types9[m]] == list(keys)
    order = np.array([key[0] for key in keys])
    ops = []
    if base8 in ('std', 'spec'):
        types_b8, allkeys8b, blocks8 = o9.build_blocks(8, verbose=False)
        assert list(allkeys8b) == list(keys[:len(allkeys8b)])
        ops += core.make_ops(blocks8, n, order, nT, None, 'std')
        if base8 == 'spec':
            _, _, sblocks = sb.build_spectral(8, verbose=False, types=types_b8)
            for which in 'rs':
                u1, u2 = sb.cos_pair(N, which)
                ops += core.make_ops(sblocks, n, order, nT, None, ('spec', u1, u2))
    print(f'N = {N}, order 9: {P} parameters, {nT} types, {len(ops)} order-8 operators ({time.time() - t0:.0f}s)',
          flush=True)
    gops, zero_types = gegen_ops(N, 9, L, types9, keys, nT, fast=fast)
    Yu, lo, span = core.box_rescale(Y)
    eA, eb = zero_rows(Yu, zero_types)
    out = {}
    for label, oo, A_, b_ in (('LP9 + order-8 blocks', ops, None, None),
                              ('LP9 + order-8 blocks + Gegenbauer', ops + gops, eA, eb)):
        res = core.cutting_plane(Yu, jq, n, oo, rounds=rounds, extra_A=A_, extra_b=b_, verbose=False)
        out[label] = {kk: v[:2] for kk, v in res.items()}
        print(f'  {label}: {out[label]} ({time.time() - t0:.0f}s)', flush=True)
    return out


if __name__ == '__main__':
    if sys.argv[1] == 'check':
        check(int(sys.argv[2]))
    elif sys.argv[1] == 'sdp9':
        N, pkl, L = int(sys.argv[2]), sys.argv[3], int(sys.argv[4])
        base8 = sys.argv[5] if len(sys.argv) > 5 else 'spec'
        rounds = int(sys.argv[6]) if len(sys.argv) > 6 else 300
        sdp9(N, pkl, L, rounds, base8)
    else:
        N, M, L = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
        base = sys.argv[5] if len(sys.argv) > 5 else 'spec'
        rounds = int(sys.argv[6]) if len(sys.argv) > 6 else 300
        sdp(N, M, L, base, rounds)
