"""Euclidean-representation test for configurations in srg(2N^2+1, 2N, 1, 2).

For an eigenvalue theta of the srg (r or s) the minimal idempotent is E = (m/n) [I + u1 A + u2 (J - I - A)] with
u1 = theta/k, u2 = (-1 - theta)/(n - k - 1).  E is positive semidefinite, so for every vertex set S the matrix
C_S = I + u1 A_S + u2 (J - I - A_S) is PSD.  A configuration type T with C_T not PSD cannot occur: y_T = 0.
Usage: python3 gram_test.py N M
"""
import sys
from fractions import Fraction
import numpy as np
import local_counting as lc


def cosines(N):
    n, k = 2 * N * N + 1, 2 * N
    d = 8 * N - 7
    rt = int(round(d ** 0.5)); assert rt * rt == d
    r, s = (-1 + rt) // 2, (-1 - rt) // 2
    out = {}
    for name, th in (('r', r), ('s', s)):
        out[name] = (th, Fraction(th, k), Fraction(-1 - th, n - k - 1))
    return out


def gram(adj, m, u1, u2):
    C = np.full((m, m), float(u2))
    for i in range(m):
        C[i, i] = 1.0
        for j in range(m):
            if i != j and (adj[i] >> j) & 1:
                C[i, j] = float(u1)
    return C


def exact_psd(adj, m, u1, u2):
    """Exact PSD test by symmetric Gaussian elimination over Q (LDL^T with zero-pivot handling)."""
    C = [[Fraction(1) if i == j else (u1 if (adj[i] >> j) & 1 else u2) for j in range(m)] for i in range(m)]
    rem = list(range(m))
    while rem:
        # pick largest diagonal
        p = max(rem, key=lambda i: C[i][i])
        if C[p][p] < 0:
            return False
        if C[p][p] == 0:
            if any(C[p][j] != 0 for j in rem):
                return False
            rem.remove(p); continue
        rem.remove(p)
        for i in rem:
            f = C[i][p] / C[p][p]
            for j in rem:
                C[i][j] -= f * C[p][j]
    return True


def main(N, M):
    types, ext = lc.build_types(M)
    cs = cosines(N)
    print(f'N = {N}: eigenvalues r = {cs["r"][0]}, s = {cs["s"][0]}; cosines r {cs["r"][1:]}, s {cs["s"][1:]}')
    bad = {}
    for m in range(1, M + 1):
        cnt = {'r': 0, 's': 0}
        for key, (adj, aut) in types[m].items():
            for name in ('r', 's'):
                th, u1, u2 = cs[name]
                w = np.linalg.eigvalsh(gram(adj, m, u1, u2))[0]
                if w < 1e-9:
                    if not exact_psd(adj, m, u1, u2):
                        cnt[name] += 1
                        bad.setdefault(key, []).append(name)
        print(f'  order {m}: {len(types[m])} types, not PSD for r: {cnt["r"]}, for s: {cnt["s"]}', flush=True)
    return types, bad


if __name__ == '__main__':
    main(int(sys.argv[1]), int(sys.argv[2]))
