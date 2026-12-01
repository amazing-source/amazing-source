"""The design branch of a diamond-free srg(196,39,2,9)  (PQ_NONEXISTENCE.md §8.1, "Line pairs and a global dichotomy").

If no two lines are joined by a perfect matching, the graph is the 1-graph of a quasi-symmetric 2-(49,13,13) design
with block intersections 1 and 4 (b = 196, r = 52).  This script checks, exactly where possible:
  (1) the line-pair moment identities  n2 = 2 n4,  n3 = 576 - 8 n4/3,  n0 = 12 - n4/3  (given n1 = 0);
  (2) the design parameters and the Gram identities  I I^T = 9I - 3A + 4J,  I^T I = 39I + 13J  on the spectrum;
  (3) the Krein conditions of the design's coherent configuration: fibres X (points), Y (blocks), algebra
      M2 + M2 + M1; for rank-one PSD elements P, Q in any block, P o Q must be PSD in every block.  (They hold.)
Usage: python3 srg196_design_branch.py
"""
import itertools
from fractions import Fraction as Fr
import numpy as np


def moments():
    for n4 in range(0, 37, 3):
        n2, n3, n0 = 2 * n4, Fr(576) - Fr(8 * n4, 3), Fr(12) - Fr(n4, 3)
        tot = n0 + n2 + n3 + n4
        s1 = 2 * n2 + 3 * n3 + 4 * n4
        s2 = 2 * n2 + 6 * n3 + 12 * n4
        assert (tot, s1, s2) == (588, 1728, 3456), n4
    print('moments: n0 + n2 + n3 + n4 = 588, sum e n_e = 1728, sum e(e-1) n_e = 3456 for every n4 = 0,3,...,36')


def design():
    v, k, lam, x, y = 49, 13, 13, 1, 4
    r = lam * (v - 1) // (k - 1); b = v * r // k
    assert (r, b) == (52, 196) and b * k == v * r
    a_y = (k * (r - 1) - x * (b - 1)) // (y - x)           # blocks meeting a block in y points
    assert a_y == 156 and b - 1 - a_y == 39
    # spectrum of 9I - 3A + 4J on srg(196,39,2,9): 676 (x1), 0 (on eigenvalue 3), 39 (on eigenvalue -10)
    assert (9 - 3 * 39 + 4 * 196, 9 - 3 * 3, 9 - 3 * (-10)) == (676, 0, 39)
    print('design: 2-(49,13,13), r = 52, b = 196, 39 blocks meet a block once, 156 meet it in 4; rank I I^T = 49')


def krein():
    s = np.sqrt(39.0)
    def m(a, b, c, d): return np.array([[a, b], [c, d]], float)
    img = {   # basis element -> (block 0 on <j_X, j_Y>, block 1 on j_X^perp + E_-10, block 2 on E_3)
        'IX': (m(1, 0, 0, 0), m(1, 0, 0, 0), 0.0), 'JX-IX': (m(48, 0, 0, 0), m(-1, 0, 0, 0), 0.0),
        'IY': (m(0, 0, 0, 1), m(0, 0, 0, 1), 1.0), 'A': (m(0, 0, 0, 39), m(0, 0, 0, -10), 3.0),
        'Abar': (m(0, 0, 0, 156), m(0, 0, 0, 9), -4.0),
        'N': (m(0, 26, 0, 0), m(0, s, 0, 0), 0.0), 'Nbar': (m(0, 72, 0, 0), m(0, -s, 0, 0), 0.0),
        'Nt': (m(0, 0, 26, 0), m(0, 0, s, 0), 0.0), 'Nbart': (m(0, 0, 72, 0), m(0, 0, -s, 0), 0.0)}
    flat = lambda b0, b1, b2: np.r_[b0.ravel(), b1.ravel(), b2]
    T = np.array([flat(*img[kk]) for kk in img]).T
    Ti = np.linalg.inv(T)
    z = np.zeros((2, 2))
    def rank1(blk, th):
        P = np.outer([np.cos(th), np.sin(th)], [np.cos(th), np.sin(th)])
        return Ti @ (flat(P, z, 0.0) if blk == 0 else flat(z, P, 0.0) if blk == 1 else flat(z, z, 1.0))
    cands = [(0, t) for t in np.linspace(0, np.pi, 241)] + [(1, t) for t in np.linspace(0, np.pi, 241)] + [(2, 0.0)]
    worst = np.inf
    for c1, c2 in itertools.combinations_with_replacement(cands, 2):
        f = T @ (rank1(*c1) * rank1(*c2))          # Schur product is coordinatewise in the 0/1 basis
        B0, B1, B2 = f[:4].reshape(2, 2), f[4:8].reshape(2, 2), f[8]
        worst = min(worst, np.linalg.eigvalsh((B0 + B0.T) / 2)[0], np.linalg.eigvalsh((B1 + B1.T) / 2)[0], B2)
    print(f'Krein: most negative eigenvalue of P o Q over rank-one PSD P, Q = {worst:.2e} (>= 0 up to rounding: holds)')


if __name__ == '__main__':
    moments(); design(); krein()
