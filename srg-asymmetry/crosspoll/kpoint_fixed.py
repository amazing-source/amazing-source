"""Projected Gegenbauer positivity with counts fixed by the parameters: the first rung of the multipoint spherical
method of arXiv:2609.37901 (multipoint SDP bounds) and arXiv:2610.20259 (Gegenbauer positivity + SRG counting),
run on the srg(v,k,1,2) family (9 and 243 exist; 99, 6273, 494019 open).

Normalized eigenspace vectors of an srg: unit vectors in R^n (n = multiplicity of theta), inner product
alpha = theta/k for adjacent vertices and beta = -(1+theta)/(v-k-1) for non-adjacent ones.  Fix a reference set R
of vertices, project every other vertex onto span(R)^perp (dimension d = n - |R|): <y',z'> = t - u^T G^-1 w and
|y'|^2 = 1 - u^T G^-1 u, where u, w are the inner products with R and G is the Gram matrix of R.  For every degree
l >= 1 the kernel |y'|^l |z'|^l P_l^(d)(<y',z'>/(|y'||z'|)) is positive semidefinite (P_l^(d) = normalized
Gegenbauer polynomial of S^(d-1)), so for any partition of the other vertices into classes the matrix of kernel sums
over pairs of classes is PSD.  When the reference type is such that the parameters fix every pair count between
classes (point, edge, line, non-edge for lambda = 1, mu = 2), each matrix is an exact rational matrix, and one
that is not PSD proves nonexistence.  Everything below is exact (fractions).
Usage: python3 -I kpoint_fixed.py [max_degree]
"""
import itertools
import sys
from fractions import Fraction as Fr


def gegenbauer(d, L):
    """Normalized Gegenbauer polynomials of S^(d-1), P_l(1) = 1, as coefficient lists (index = power)."""
    P = [[Fr(1)], [Fr(0), Fr(1)]]
    for l in range(1, L):
        a = [Fr(0)] + [c * (2 * l + d - 2) for c in P[l]]
        b = P[l - 1] + [Fr(0)] * (len(a) - len(P[l - 1]))
        P.append([(x - l * y) / (l + d - 2) for x, y in zip(a, b)])
    return P


def inv(G):
    m = len(G)
    A = [list(map(Fr, row)) + [Fr(int(i == j)) for j in range(m)] for i, row in enumerate(G)]
    for c in range(m):
        p = next(r for r in range(c, m) if A[r][c] != 0)
        A[c], A[p] = A[p], A[c]
        piv = A[c][c]
        A[c] = [x / piv for x in A[c]]
        for r in range(m):
            if r != c and A[r][c] != 0:
                f = A[r][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return [row[m:] for row in A]


def det(M):
    M = [row[:] for row in M]
    n, s = len(M), Fr(1)
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != 0), None)
        if p is None:
            return Fr(0)
        if p != c:
            M[c], M[p] = M[p], M[c]
            s = -s
        s *= M[c][c]
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]
            M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return s


def psd(M):
    """Exact: a symmetric matrix is PSD iff every principal minor is >= 0.  Returns (ok, worst minor, its index set)."""
    n, worst = len(M), (Fr(0), ())
    for r in range(1, n + 1):
        for S in itertools.combinations(range(n), r):
            dm = det([[M[i][j] for j in S] for i in S])
            if dm < worst[0]:
                worst = (dm, S)
    return worst[0] >= 0, worst


def bases(v, k):
    """Reference types for lambda = 1, mu = 2 whose pair counts the parameters fix.
    Each: (name, reference adjacency matrix, classes [(name, size, adjacency to each reference vertex)],
    ordered adjacent pair counts {(P, Q): number of (y, z), y in P, z in Q, y ~ z})."""
    f = v - 3 - 3 * (k - 2)
    D = v - 2 * k
    out = []
    out.append(('point', [[0]], [('N', k, (1,)), ('M', v - k - 1, (0,))],
                {('N', 'N'): k, ('N', 'M'): k * (k - 2), ('M', 'M'): (v - k - 1) * (k - 2)}))
    near = {('A1', 'A1'): k - 2, ('A2', 'A2'): k - 2, ('A3', 'A3'): k - 2,
            ('A1', 'A2'): k - 2, ('A1', 'A3'): k - 2, ('A2', 'A3'): k - 2,
            ('A1', 'F'): (k - 2) * (k - 4), ('A2', 'F'): (k - 2) * (k - 4), ('A3', 'F'): (k - 2) * (k - 4),
            ('F', 'F'): f * (k - 6)}
    out.append(('line', [[0, 1, 1], [1, 0, 1], [1, 1, 0]],
                [('A1', k - 2, (1, 0, 0)), ('A2', k - 2, (0, 1, 0)), ('A3', k - 2, (0, 0, 1)), ('F', f, (0, 0, 0))],
                near))
    edge = dict(near)
    edge[('C', 'A3')] = k - 2
    out.append(('edge', [[0, 1], [1, 0]],
                [('C', 1, (1, 1)), ('A1', k - 2, (1, 0)), ('A2', k - 2, (0, 1)), ('A3', k - 2, (0, 0)),
                 ('F', f, (0, 0))], edge))
    a1d = 2 * (k - 3) + (k - 4) ** 2
    dd = D * k - (2 * (k - 4) + 2 * a1d)
    out.append(('non-edge', [[0, 0], [0, 0]],
                [('C', 2, (1, 1)), ('A1', k - 2, (1, 0)), ('A2', k - 2, (0, 1)), ('D', D, (0, 0))],
                {('C', 'A1'): 2, ('C', 'A2'): 2, ('C', 'D'): 2 * (k - 4), ('A1', 'A1'): k - 4,
                 ('A2', 'A2'): k - 4, ('A1', 'A2'): 2 * k - 6, ('A1', 'D'): a1d, ('A2', 'D'): a1d, ('D', 'D'): dd}))
    # non-edge with A1, A2 split into the partners of the two common neighbours (W) and the rest (R);
    # e = number of edges between the two W pairs (0, 1 or 2) is not fixed, so every value is tried
    for e in range(3):
        out.append((f'non-edge split e={e}', [[0, 0], [0, 0]],
                    [('C', 2, (1, 1)), ('W1', 2, (1, 0)), ('R1', k - 4, (1, 0)), ('W2', 2, (0, 1)),
                     ('R2', k - 4, (0, 1)), ('D', D, (0, 0))],
                    {('C', 'W1'): 2, ('C', 'W2'): 2, ('C', 'D'): 2 * (k - 4), ('R1', 'R1'): k - 4,
                     ('R2', 'R2'): k - 4, ('W1', 'W2'): e, ('W1', 'R2'): 2 - e, ('R1', 'W2'): 2 - e,
                     ('R1', 'R2'): 2 * k - 10 + e, ('W1', 'D'): 2 * (k - 3), ('R1', 'D'): (k - 4) ** 2,
                     ('W2', 'D'): 2 * (k - 3), ('R2', 'D'): (k - 4) ** 2, ('D', 'D'): dd}))
    return out


def check(v, k, theta, n, L):
    alpha, beta = Fr(theta, k), Fr(-(1 + theta), v - k - 1)
    ip = lambda adj: alpha if adj else beta
    res = []
    for name, RA, classes, adj in bases(v, k):
        m = len(RA)
        d = n - m
        if d < 2 or any(c[1] < 0 for c in classes):
            continue
        G = [[Fr(1) if i == j else ip(RA[i][j]) for j in range(m)] for i in range(m)]
        Gi = inv(G)
        prof = {c[0]: [ip(a) for a in c[2]] for c in classes}
        size = {c[0]: c[1] for c in classes}
        q = lambda a, b: sum(a[i] * Gi[i][j] * b[j] for i in range(m) for j in range(m))
        nrm = {c: 1 - q(prof[c], prof[c]) for c in prof}
        names = [c[0] for c in classes if c[1] > 0]
        cnt = lambda P, Q: adj.get((P, Q), adj.get((Q, P), 0))
        P = gegenbauer(d, L)
        worst = None
        for l in range(1, L + 1):
            M = []
            for A in names:
                row = []
                for B in names:
                    N2 = nrm[A] * nrm[B]
                    kern = lambda t: sum(P[l][j] * (t - q(prof[A], prof[B])) ** j * N2 ** ((l - j) // 2)
                                         for j in range(l % 2, l + 1, 2))
                    na = cnt(A, B)
                    nd = size[A] if A == B else 0
                    nn = size[A] * size[B] - nd - na
                    row.append(nd * nrm[A] ** l + na * kern(alpha) + nn * kern(beta))
                M.append(row)
            ok, (wm, S) = psd(M)
            if not ok:
                worst = (l, float(wm), [names[i] for i in S])
                break
        res.append((name, d, worst))
    return res


def main():
    L = int(sys.argv[1]) if len(sys.argv) > 1 else 30
    family = [(9, 4), (243, 22), (99, 14), (6273, 112), (494019, 994)]
    for v, k in family:
        # eigenvalues r, s of srg(v,k,1,2): x^2 + x - (k - 2) = 0; multiplicities f, g
        import math
        D = 1 + 4 * (k - 2)
        rt = math.isqrt(D)
        r, s = (-1 + rt) // 2, (-1 - rt) // 2
        g = (k + r * (v - 1)) // (r - s)
        f = v - 1 - g
        for theta, n in ((r, f), (s, g)):
            out = check(v, k, theta, n, L)
            fails = [o for o in out if o[2]]
            tag = 'FAILS' if fails else 'passes'
            print(f'srg({v},{k},1,2) theta={theta} n={n}: {tag} all {len(out)} reference types up to degree {L}')
            for name, d, w in fails:
                print(f'   {name} (d={d}): degree {w[0]} minor {w[1]:.3e} on classes {w[2]}')


if __name__ == '__main__':
    main()
