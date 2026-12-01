"""The symmetric conference matrix of order 86 of arXiv:2610.08893 (12 x 12 array of 7 x 7 circulants with two
border rows, automorphism group C7 x| C3), rebuilt from the integer matrix M printed in the paper.
Checks C^2 = 85 I, the stated automorphisms, and for one root in each of the ten orbits: |Aut| of the
descendant (nauty), the 4-vertex condition (zero spread of eps), and the spread of eps.
Usage: python3 conf86_check.py
"""
import numpy as np
import dc_conference_4vc as dc
from fourvc_scan import eps_matrix

M = [[126, 104, 104, 1, 105, 23, 7, 21, 19, 23, 23, 23],
     [22, 126, 104, 23, 1, 105, 44, 88, 98, 57, 75, 101],
     [22, 22, 0, 105, 105, 23, 93, 115, 47, 44, 88, 98],
     [1, 105, 23, 0, 23, 23, 45, 89, 99, 77, 113, 43],
     [23, 1, 23, 105, 0, 23, 58, 78, 116, 51, 15, 85],
     [105, 23, 105, 105, 105, 126, 52, 26, 70, 65, 33, 9],
     [97, 52, 59, 53, 92, 44, 24, 89, 53, 63, 4, 67],
     [41, 26, 79, 27, 114, 88, 27, 66, 99, 37, 95, 16],
     [73, 70, 117, 71, 46, 98, 45, 71, 36, 2, 25, 119],
     [105, 29, 52, 51, 77, 3, 125, 37, 64, 60, 74, 28],
     [105, 83, 26, 15, 113, 5, 32, 123, 25, 82, 90, 100],
     [105, 39, 70, 85, 43, 17, 67, 8, 111, 56, 38, 102]]
t = [1, 1, 1, -1, -1, -1, 1, 1, 1, -1, -1, -1]


def build():
    n = 86; C = np.zeros((n, n), np.int64)
    pos = lambda i, a: 2 + 7 * i + a
    C[0, 1] = C[1, 0] = 1
    for i in range(12):
        for a in range(7):
            C[0, pos(i, a)] = C[pos(i, a), 0] = 1
            C[1, pos(i, a)] = C[pos(i, a), 1] = t[i]
    for i in range(12):
        for j in range(12):
            for a in range(7):
                for b in range(7):
                    r = (b - a) % 7
                    s = -1 if (M[i][j] >> r) & 1 else 1
                    if i == j and r == 0:
                        s = 0
                    C[pos(i, a), pos(j, b)] = s
    return C


def main():
    C = build()
    print('symmetric:', (C == C.T).all(), '; C^2 = 85 I:', (C @ C == 85 * np.eye(86, dtype=np.int64)).all(), flush=True)
    pos = lambda i, a: 2 + 7 * i + a
    sig = {6: 7, 7: 8, 8: 6, 9: 10, 10: 11, 11: 9}
    g = [0, 1] + [pos(i, (a + 1) % 7) for i in range(12) for a in range(7)]
    h = [0, 1] + [pos(sig.get(i, i), (2 * a) % 7) for i in range(12) for a in range(7)]
    for name, perm in (('g', g), ('h', h)):
        P = np.zeros((86, 86), np.int64)
        for x in range(86):
            P[perm[x], x] = 1
        T = P @ C @ P.T
        # automorphism of the two-graph: T is a switching of C
        d = T[0] * C[0]; d[0] = 1
        print(f'{name} preserves the two-graph:', (T * np.outer(d, d) == C).all() or (T == C).all(), flush=True)
    roots = [('inf', 0), ("inf'", 1), ('(0,0)', 2), ('(1,0)', 9), ('(2,0)', 16), ('(3,0)', 23), ('(4,0)', 30),
             ('(5,0)', 37), ('(6,0)', 44), ('(9,0)', 65)]
    iu = np.triu_indices(85, 1)
    for name, r in roots:
        A = dc.descendant(C, r)
        k = A.sum(1)
        E = eps_matrix(A); adj = A[iu] == 1
        ve, vn = E[iu][adj], E[iu][~adj]
        k4 = None
        print(f'root {name:6s}: regular {len(set(k.tolist())) == 1} (k = {k[0]}), |Aut| = {dc.aut_order(A)}, '
              f'4VC {dc.is4vc(A)}, eps on edges {ve.min()}-{ve.max()}, on non-edges {vn.min()}-{vn.max()}, '
              f'spread {ve.var() * len(ve) + vn.var() * len(vn):.1f}', flush=True)


if __name__ == '__main__':
    main()
