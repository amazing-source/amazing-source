"""srg(196,39,2,9), diamond-free: no automorphism group contains F21 = <z, h | z^7 = h^3 = 1, h z h^-1 = z^2>.

Setting (proved in PQ_NONEXISTENCE.md §8.1 item 9).  z is fixed-point-free with 28 orbits: 21 heptagons (7 for each
internal connection set {±1}, {±2}, {±3}) and 7 cocliques.  B = z-orbit matrix, B^2 = 30 I - 7 B + 63 J.  With
E the idempotent of the eigenvalue -10, the orbit sums h_i = sqrt(13) * sum_{v in O_i} E e_v have Gram matrix
H = 9 J + 21 I - 7 B = 91 * (projection of rank 6).  So the h_i span V = Fix_z(E_-10) (dimension 6), with norms 16
(heptagon) and 30 (coclique), all products = 2 (mod 7), sum h_i = 0, sum h_i h_i^T = 91 I.  Cauchy-Schwarz gives
B_ij <= 3 (hep-hep), 4 (hep-coc), 5 (coc-coc).

h permutes the z-orbits (pi, order 3) and, with representatives chosen along each pi-cycle, h(i, t) = (pi(i), 2t).
An h-fixed z-orbit has connection set fixed by doubling, so it is a coclique, and h fixes exactly one of its
vertices.  Let K = number of h-fixed z-orbits (K = 28 mod 3, K <= 7, so K in {1, 4, 7}), beta = sum over pi-cycles c of
b_c = B(i_c, pi(i_c)), a1(h) = #{v : v ~ hv} = 3 beta.  h acts on V as an orthogonal R with R h_i = h_{pi(i)}; F = Fix(R)
= Fix_{F21}(E_-10), and for a cycle c the three orbit sums are (f_c, w^m p_c) with f_c in F, p_c in P = F^perp.
With t = tr(h | E_-10) = (36 + 3K - a1)/13:  dim F = (42 + 14 t)/21, so t in {-3, 0, 3} and dim F in {0, 2, 4}.
  t = -3: dim F = 0, but h_0 (an h-fixed orbit) lies in F with norm 30.  Impossible.
  t =  0: dim F = 2.
     K = 1: part (a) below (square classes).
     K = 4, 7: three norm-30 vectors h_j with products in {9, 2, -12, -19} never lie in a plane: part (b).
  t =  3: dim F = 4 and P is one complex line on which R is multiplication by w = e^{2 pi i/3}.
     For cycles c != c' the three products <h_{i_c}, h_{pi^m i_c'}> = <f_c, f_c'> + Re(w^m conj(p_c) p_c'), so
     sum_m (B_m - mean)^2 = (3/2)|p_c|^2 |p_c'|^2 / 49 = (2/3) n with n = (1+b)(1+b'), (1+b)(3+b'), (3+b)(3+b')
     (hep-hep, hep-coc, coc-coc), and n must be a norm x^2 - xy + y^2 (it equals d1^2 - d1 d2 + d2^2 for the
     differences of the triple).  Part (c): exhaustive search of the F-part (4-dimensional) with these products.
Usage: python3 srg196_f21.py
"""
import itertools
from fractions import Fraction as Fr
import numpy as np


def squarefree_class(q):
    q = Fr(q)
    m = q.numerator * q.denominator
    s, p = 1, 2
    while p * p <= m:
        e = 0
        while m % p == 0:
            m //= p; e += 1
        if e % 2:
            s *= p
        p += 1
    return s * m


def part_a():
    """K = 1, t = 0: h_0 in F (dim 2), |h_0|^2 = 30; for the 9 cycles <h_0, f_c> = 9 - 7 B_0c, |f_c|^2 = (N + 2(9 - 7 b))/3.
    sum h = 0 and the frame in direction h_0 give sum B_0c = 13 and sum B_0c^2 = 31; t = 0 gives sum b_c = 13.
    Writing f_c = (alpha_c, gamma_c) in the basis (h_0/|h_0|, its normal): 3<f_c, f_c'> is an integer
    (= 27 - 7 * sum_m B(i_c, pi^m i_c')), so gamma_c gamma_c' is rational: all g_c = gamma_c^2 lie in one square class."""
    N = {'hep': 16, 'coc': 30}
    opts = {}
    for typ in N:
        L = []
        for b in range(0, 6):
            for B in range(0, 6):
                g = Fr(N[typ] + 2 * (9 - 7 * b), 3) - Fr((9 - 7 * B) ** 2, 30)
                if g > 0:
                    L.append((b, B, squarefree_class(g)))
        opts[typ] = L
    hits = 0
    for cl in {o[2] for t in opts for o in opts[t]}:
        H = [o for o in opts['hep'] if o[2] == cl]
        C = [o for o in opts['coc'] if o[2] == cl]
        for hs in itertools.combinations_with_replacement(H, 7):
            for cs in itertools.combinations_with_replacement(C, 2):
                a = hs + cs
                if sum(o[1] for o in a) == 13 and sum(o[1] ** 2 for o in a) == 31 and sum(o[0] for o in a) == 13:
                    hits += 1
    print(f'(a) K=1, t=0: assignments with g_c in one square class and the three sums right: {hits}')
    return hits == 0


def part_b():
    vals = [9, 2, -12, -19]
    sing = [(a, b, c) for a, b, c in itertools.product(vals, repeat=3)
            if 30 ** 3 + 2 * a * b * c - 30 * (a * a + b * b + c * c) == 0]
    print(f'(b) singular Gram matrices of three norm-30 vectors with products in {vals}: {len(sing)}')
    return not sing


def is_norm(m):
    return any(x * x - x * y + y * y == m for x in range(-12, 13) for y in range(-12, 13))


def means(n, cap):
    """means of integer triples in [0, cap] whose differences d1, d2 have d1^2 - d1 d2 + d2^2 = n"""
    out = set()
    for d1 in range(-cap, cap + 1):
        for d2 in range(-cap, cap + 1):
            if d1 * d1 - d1 * d2 + d2 * d2 == n:
                t = (0, d1, d2); lo = min(t); t = tuple(x - lo for x in t)
                for a in range(cap + 1 - max(t)):
                    out.add(Fr(3 * a + sum(t), 3))
    return sorted(out)


def search(K, hb, cb):
    """F-part search for t = 3: vectors h_j (j < K, norm 30) and f_c (cycles) in R^4."""
    V = [('fix', Fr(30), 1, None)] * K
    V += [('hep', Fr(16 + 2 * (9 - 7 * b), 3), 3, b) for b in hb]
    V += [('coc', Fr(30 + 2 * (9 - 7 * b), 3), 3, b) for b in cb]
    n = len(V)
    pn = lambda v: (1 + v[3]) if v[0] == 'hep' else (3 + v[3])

    def allowed(i, j):
        a, b = V[i], V[j]
        if a[0] == 'fix' and b[0] == 'fix':            # S_jk is a union of {0}, {1,2,4}, {3,5,6}; B <= 5
            return [9 - 7 * B for B in (0, 1, 3, 4)]
        if a[0] == 'fix' or b[0] == 'fix':
            o = b if a[0] == 'fix' else a
            return [9 - 7 * B for B in range((4 if o[0] == 'hep' else 5) + 1)]
        cap = 3 if a[0] == b[0] == 'hep' else (5 if a[0] == b[0] == 'coc' else 4)
        return [9 - 7 * m for m in means(pn(a) * pn(b), cap)]
    AL = [[np.array([float(x) for x in allowed(i, j)]) if i != j else None for j in range(n)] for i in range(n)]
    W = np.array([float(v[2]) for v in V])
    stats = {'nodes': 0, 'depth': {}, 'sols': 0}

    def rec(k, X, basis):
        stats['nodes'] += 1
        stats['depth'][k] = stats['depth'].get(k, 0) + 1
        if k == n:
            G = np.array([[X[a] @ X[b] for b in range(n)] for a in range(n)])
            if np.abs(G @ W).max() < 1e-6 and np.abs(G @ np.diag(W) @ G - 91 * G).max() < 1e-5:
                stats['sols'] += 1
            return
        r = len(basis)
        Bm = np.array([X[b] for b in basis]) if r else np.zeros((0, 4))
        for vals in itertools.product(*[AL[k][b] for b in basis]):
            u = Bm.T @ np.linalg.solve(Bm @ Bm.T, np.array(vals)) if r else np.zeros(4)
            rest = float(V[k][1]) - u @ u
            if rest < -1e-7 or (r == 4 and rest > 1e-7):
                continue
            v, nb = u, basis
            if r < 4 and rest > 1e-7:            # extend the span; WLOG along the next axis
                v = u.copy(); v[r] = np.sqrt(rest); nb = basis + [k]
            if any(np.min(np.abs(AL[k][a] - v @ X[a])) > 1e-6 for a in range(k) if a not in basis):
                continue
            S = sum(W[a] * np.outer(X[a], X[a]) for a in range(k)) + W[k] * np.outer(v, v)
            if np.linalg.eigvalsh(S)[-1] > 91 + 1e-6:       # partial frame operator <= 91 I
                continue
            if k > 0 and V[k] == V[k - 1] and V[k][0] != 'fix':   # interchangeable cycles: sorted
                if tuple(round(v @ X[j], 6) for j in range(K)) < tuple(round(X[k - 1] @ X[j], 6) for j in range(K)):
                    continue
            rec(k + 1, X + [v], nb)
    rec(0, [], [])
    return stats


def part_c():
    ok = True
    for K in (1, 4, 7):
        beta = (36 + 3 * K - 39) // 3          # t = 3
        ncoc = (7 - K) // 3
        assigns = []
        for hb in itertools.combinations_with_replacement(range(3), 7):        # |f_c|^2 >= 0: b <= 2 (hep), 3 (coc)
            for cb in itertools.combinations_with_replacement(range(4), ncoc):
                if sum(hb) + sum(cb) != beta:
                    continue
                p = [1 + b for b in hb] + [3 + b for b in cb]
                if all(is_norm(p[i] * p[j]) for i in range(len(p)) for j in range(i + 1, len(p))):
                    assigns.append((hb, cb))
        for hb, cb in assigns:
            st = search(K, hb, cb)
            print(f'(c) K={K}, t=3, beta={beta}: heptagon b={hb}, coclique b={cb}: {st["sols"]} configurations '
                  f'({st["nodes"]} nodes; by depth {dict(sorted(st["depth"].items()))})')
            ok &= st['sols'] == 0
        if not assigns:
            print(f'(c) K={K}, t=3: no b-assignment passes the norm test')
    return ok


if __name__ == '__main__':
    a, b, c = part_a(), part_b(), part_c()
    print('F21 excluded' if (a and b and c) else 'NOT excluded')
