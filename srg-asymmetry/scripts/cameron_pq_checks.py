"""Checks on Cameron, 'Partial quadrangles' (1975).  Cameron's notation: PQ(r, k, t) has r lines per point, k
points per line and t common neighbours of non-collinear points (modern PQ(s, t', mu) = (k - 1, r - 1, t)).

(1) Theorem 1 versus the Krein conditions: is Cameron's inequality one of them?
(2) Cameron's question after Theorem 3: is the pentagon the only PQ whose dual is a PQ but which is not a GQ?
    By Theorem 3 these are exactly the PQs with r = k (and t < r).  Test all feasible parameter sets.
Usage: python3 cameron_pq_checks.py [kmax]
"""
import sys, math
from fractions import Fraction as F


def srg_params(r, k, t):
    a = r * (k - 1)                                    # valency
    v = 1 + a + F(r * (r - 1) * (k - 1) ** 2, t)
    return v, a, k - 2, t


def cameron_lhs_rhs(r, k, t):
    alpha = F(r * (r - 1) * (k - 1) ** 2, t) - 1 - r * (k - 1) + t
    return ((k - 1) * (r - 2) + (t - 1) * (t - 2)) * alpha, t * (r - 2) ** 2 * (k - 1) ** 2


def eigen(v, a, lam, mu):
    disc = (lam - mu) ** 2 + 4 * (a - mu)
    sq = math.sqrt(disc)
    r_, s_ = ((lam - mu) + sq) / 2, ((lam - mu) - sq) / 2
    return r_, s_, disc


def krein(v, a, lam, mu):
    r_, s_, _ = eigen(float(v), a, lam, mu)
    k = a
    k1 = (r_ + 1) * (k + r_ + 2 * r_ * s_) - (k + r_) * (s_ + 1) ** 2      # <= 0 required
    k2 = (s_ + 1) * (k + s_ + 2 * r_ * s_) - (k + s_) * (r_ + 1) ** 2      # <= 0 required
    return k1, k2


def feasible(v, a, lam, mu):
    if v.denominator != 1:
        return False, 'v not integral'
    v = int(v)
    r_, s_, disc = eigen(v, a, lam, mu)
    num = 2 * a + (v - 1) * (lam - mu)
    sq = math.isqrt(disc)
    if sq * sq == disc:
        if num % sq or ((v - 1) - num // sq) % 2:
            return False, 'multiplicities not integral'
        f = ((v - 1) - num // sq) // 2; g = v - 1 - f
    else:
        if num != 0:
            return False, 'irrational eigenvalues, not conference'
        f = g = (v - 1) // 2
    if f <= 0 or g <= 0:
        return False, 'multiplicity <= 0'
    k1, k2 = krein(v, a, lam, mu)
    if k1 > 1e-9 or k2 > 1e-9:
        return False, 'Krein'
    if v > f * (f + 3) // 2 or v > g * (g + 3) // 2:
        return False, 'absolute bound'
    return True, f'feasible (v={v}, multiplicities {f}, {g})'


def main(kmax=3000):
    # (1) Cameron's Theorem 1 against the two Krein conditions, over many PQ parameter triples
    agree = {0: 0, 1: 0}; total = 0
    for r in range(3, 60):
        for k in range(2, 30):
            for t in range(1, r):
                v, a, lam, mu = srg_params(r, k, t)
                lhs, rhs = cameron_lhs_rhs(r, k, t)
                cam_ok = lhs >= rhs
                k1, k2 = krein(v, a, lam, mu)
                total += 1
                agree[0] += cam_ok == (k1 <= 1e-9)
                agree[1] += cam_ok == (k2 <= 1e-9)
    print(f'(1) {total} PQ triples (r < 60, k < 30): Cameron Thm 1 agrees with Krein condition 1 on {agree[0]}, '
          f'with Krein condition 2 on {agree[1]}')
    # (2) self-dual-type PQs: r = k, t < r
    hits = []
    for k in range(2, kmax + 1):
        r = k
        for t in range(1, r):
            v, a, lam, mu = srg_params(r, k, t)
            ok, why = feasible(v, a, lam, mu)
            if ok:
                hits.append((r, k, t, why))
    print(f'(2) PQs with r = k <= {kmax}, t < r, passing integrality + Krein + absolute bound: {len(hits)}')
    for h in hits[:20]:
        print('   ', h)


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 3000)
