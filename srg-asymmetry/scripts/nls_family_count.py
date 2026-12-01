"""The g = k ("negative Latin square") family of diamond-free strongly regular graphs,
    srg((n^2+3n-L)^2, n(n^2+3n-L+1), L, n(n+1)),   L = lambda,  lines of size q = L + 2,
and the generalisation of Mohammadian-Tayfeh-Rezaie's counting argument (their Theorem 12, (676,108,2,20)).

Setting.  Calderbank's Theorem 12.1, case (5) (Calderbank-Kantor 1986): a linear representation of a partial
quadrangle (a two-character cap in PG(d-1, q)) of this type has v = q^d with (2n+3)^2 = 4 q^(d/2) + 4q + 1; the
solutions were found by Bremner-Calderbank-Hanlon-Morton-Wolfskill (q = 3), Beukers (q = 4) and Tzanakis-Wolfskill
(all q): n = q - 1 (ovoids, every q); q = 3: n = 1, 2, 4 (9, 81, 729); q = 4: n = 2, 3, 10 (64, 256, 16384).
Bondarenko-Radchenko proved every graph in the family with L = 1 is linear; Mohammadian-Tayfeh-Rezaie did L = 2
under an extra hypothesis.

Counting (needs only g = k and diamond-freeness).  Since g = k, N[u] is a star complement for the eigenvalue n, and
for v, w not adjacent to u,
    (n - L + 1) p_u(v, w) + q_u(v, w) = L(n + 1) if v ~ w,  mu otherwise                  (M-TR (6))
(p_u = common neighbours of u, v, w; q_u = edges between N(u, v) and N(u, w)).  Take u !~ v, w in N(u, v), the
line l = {w, v_1, ..., v_{L+1}} through v, w.  Let s_i be the number of the t = k/(L+1) - 1 lines through u other
than uw that are adjacent to exactly i of the v_j.  Then
    sum s_i = t,   sum i s_i = (L+1)(mu - 1),   sum C(i,2) s_i = C(L+1,2) ((L-1)n + 2L - 1),
because for adjacent v_j, v_l: p_u = 1 (only w) and q_u counts the lines through u met by both.
The system with s_i >= 0, 0 <= i <= L+1, is a small LP; infeasibility rules the parameter set out.
Usage: python3 nls_family_count.py [Lmax] [nmax]
"""
import sys
from fractions import Fraction
from math import comb
from scipy.optimize import linprog


def members(Lmax, nmax):
    for L in range(1, Lmax + 1):
        for n in range(1, nmax + 1):
            v = (n * n + 3 * n - L) ** 2
            k = n * (n * n + 3 * n - L + 1)
            mu = n * (n + 1)
            if n * n + 3 * n - L <= 1 or k % (L + 1):
                continue
            t = k // (L + 1) - 1                      # lines through u other than uw
            if mu > t + 1 or L > n - 1 and n > 0 and L >= n:   # need L <= n - 1 (n not an eigenvalue of N[u])
                continue
            yield L, n, v, k, mu, t


def feasible(L, n, mu, t):
    m = L + 1
    q = (L - 1) * n + 2 * L - 1
    A = [[1] * (m + 1), list(range(m + 1)), [comb(i, 2) for i in range(m + 1)]]
    b = [t, m * (mu - 1), comb(m, 2) * q]
    res = linprog(c=[0] * (m + 1), A_eq=A, b_eq=b, bounds=[(0, None)] * (m + 1), method='highs')
    return res.status == 0


def is_prime_power(x):
    if x < 2:
        return False
    for p in range(2, x + 1):
        if x % p == 0:
            while x % p == 0:
                x //= p
            return x == 1
    return False


def main(Lmax=12, nmax=40):
    print('L  q=L+2  n: v  survives-count?  linear (Calderbank/Tzanakis-Wolfskill)?')
    for L in range(1, Lmax + 1):
        q = L + 2
        out = []
        for (LL, n, v, k, mu, t) in members(Lmax, nmax):
            if LL != L:
                continue
            ok = feasible(L, n, mu, t)
            # a linear representation needs v = q^d, i.e. (2n+3)^2 = 4 q^(d/2) + 4q + 1 (Calderbank's case (5))
            lin = ' LINEAR-type v' if is_prime_power(q) and is_power(v, q) else ''
            out.append(f'n={n}:{v}{"" if ok else " KILLED"}{lin}')
        print(f'{L:>2} {q:>3}  ' + '; '.join(out))


def is_power(v, q):
    while v % q == 0:
        v //= q
    return v == 1


if __name__ == '__main__':
    a = [int(x) for x in sys.argv[1:]]
    main(*a)
