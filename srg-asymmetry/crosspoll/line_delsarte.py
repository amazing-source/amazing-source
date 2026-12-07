"""Gegenbauer (Delsarte) inequalities for the 231 line vectors of srg(99,14,1,2), every degree, both eigenspaces.

A line vector is the sum of the three point vectors of a line.  Per line L: 18 lines meet it; of the 212 disjoint
lines, x_e have e edges to L, with x3 = prisms per line (0..12), x2 = 36 - 3 x3, x1 = 144 + 3 x3, x0 = 32 - x3
(derived from lambda = 1, mu = 2).  So the angle distribution of the line code is affine in x3, and every degree k
gives a linear inequality.  'plain': sum over pairs of lines of P_k(cos) >= 0.  'joint': with the 99 point vectors,
[[A_k, B_k], [B_k, C_k]] is PSD (A: point pairs, B: point-line pairs, C: line pairs), so C_k >= B_k^2 / A_k.
n3 = 3 (1386 - prisms) = 3 (1386 - 231 x3 / 2).
"""
from mpmath import mp, mpf, sqrt

mp.dps = 60


def geg(d, K, x):
    P = [mpf(1), x]
    for k in range(1, K):
        P.append(((2 * k + d - 2) * x * P[k] - k * P[k - 1]) / (k + d - 2))
    return P


def bounds(d, a, b, K=80, joint=True):
    nl = 3 + 6 * a
    r = sqrt(nl)
    ci = (1 + 4 * a + 4 * b) / nl                                  # lines through a common point
    ce = [(e * a + (9 - e) * b) / nl for e in range(4)]            # disjoint lines with e edges
    cpl = [(1 + 2 * a) / r, (a + 2 * b) / r, (3 * b) / r]          # point on line, adjacent to one point, to none
    Pa, Pb, Pi = geg(d, K, a), geg(d, K, b), geg(d, K, ci)
    Pe = [geg(d, K, c) for c in ce]
    Pp = [geg(d, K, c) for c in cpl]
    lo, hi, log = mpf(0), mpf(12), []
    for k in range(1, K + 1):
        A = 99 * (1 + 14 * Pa[k] + 84 * Pb[k])
        B = 99 * (7 * Pp[0][k] + 84 * Pp[1][k] + 140 * Pp[2][k])
        c0 = 231 * (1 + 18 * Pi[k] + 32 * Pe[0][k] + 144 * Pe[1][k] + 36 * Pe[2][k])
        c1 = 231 * (-Pe[0][k] + 3 * Pe[1][k] - 3 * Pe[2][k] + Pe[3][k])
        need = (B * B / A if A > mpf(10) ** -40 else mpf(0)) if joint else mpf(0)
        if abs(c1) < mpf(10) ** -40:
            if c0 < need - mpf(10) ** -30:
                log.append(f'degree {k}: infeasible')
            continue
        bnd = (need - c0) / c1
        if c1 > 0 and bnd > lo:
            lo = bnd
            log.append(f'degree {k}: x3 >= {float(bnd):.6f}')
        if c1 < 0 and bnd < hi:
            hi = bnd
            log.append(f'degree {k}: x3 <= {float(bnd):.6f}')
    return lo, hi, log


if __name__ == '__main__':
    for name, d, a, b in (('E_-4', 44, mpf(-2) / 7, mpf(1) / 28), ('E_3', 54, mpf(3) / 14, mpf(-1) / 21)):
        for joint in (False, True):
            lo, hi, log = bounds(d, a, b, joint=joint)
            n3lo, n3hi = 3 * (1386 - 231 * hi / 2), 3 * (1386 - 231 * lo / 2)
            print(f'{name} (dim {d}), {"joint" if joint else "plain"}: prisms per line in [{float(lo):.4f}, '
                  f'{float(hi):.4f}], n3 in [{float(n3lo):.2f}, {float(n3hi):.2f}]  {"; ".join(log)}')
