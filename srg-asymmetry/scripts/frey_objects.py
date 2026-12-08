"""FREY_SEARCH.md: exact checks for the arithmetic objects a 99-graph produces.

Every check can fail. Each line ends in PASS or FAIL; the script exits 1 on any FAIL. Lines marked INFO are
dimension counts and order-of-magnitude estimates, not checks. All arithmetic is exact (Python integers and
fractions; numpy int64 products whose entries stay below 10^5).

  F1. The canonical lattice A_99^[10]: A_99 glued with the subgroup of order 10 of its discriminant group Z/100.
      It is integral, odd and unimodular; its nonzero glue classes have minimum k(10 - k) >= 9, so it has no vector
      of norm 1 and exactly the 9900 roots of A_99. The integral overlattice of A_99 of index 10 is unique, so
      A_99 is not a sublattice of Z^99. Over all n with n + 1 = s^2 <= 144 the same test finds norm-1 vectors
      only at s = 2 (A_3^[2] = Z^3).
  F2. Controls for the construction Lambda = (1/7)(S Z^n + 49 Z^n). srg(50,28,15,16) (Seidel S^2 = 49 I): Lambda
      is Z^50, with a frame of norm-1 vectors, and the Z/49 code spanned by the rows of S is self-dual of type
      49^16 7^18. The mod-7 impostor of MOD7_CODE.md / TWO_PHENOMENA.md (srg(50,28,15,16) beside Paley(49), S^2 = 0
      mod 7 but not mod 49): Lambda is not integral and the Z/49 code is not self-orthogonal.
  F3. Pseudo-simplices. The Paley II Hadamard matrix of order 100 (q = 49) gives a 0/1 matrix N with
      N^T N = 25 (I + J): a regular 99-simplex in Z^99 with squared edge 50, i.e. 5 A_99 inside Z^99.
  F4. The divisibility lemma: if V is a square integer matrix with V^T V = m^2 (I + J), of order n with
      n + 1 = s^2 and gcd(m, s) = 1, then V 1 = 0 modulo every prime dividing s. Exhaustive at n = 3 for odd
      m <= 11; at n = 8, m = 1 there is no solution at all (as the F1 test predicts: A_8^[3] = E_8); and on random
      solutions at n = 8, m = 2.
  F5. No integer V with V^T V = 49 (I + J) is invariant under a regular action of a group of order 99. Both such
      groups are abelian. Complete Fourier classification over each, with positive controls (target V V* = 49).
  F6. The 1 + 49 + 49 ansatz with blocks x0 I + x1 A + x2 B in the Bose-Mesner algebra of Paley(49) (A its
      adjacency matrix, B that of the complement). It has solutions of V^T V = 49 (I + J), for example
      V = [[0, 5 1^T, 5 1^T], [1, 4I + A, A - 3I], [1, A - 3I, 4I + A]]: a regular 99-simplex in Z^99 with squared
      edge 98, i.e. 7 A_99 inside Z^99. The search is exhaustive over the integral algebra; none of its solutions
      is a Seidel matrix. (An earlier version searched only integer combinations of I, J, Q, which misses A.)
      Proposition 4.6(b): the symmetries x -> Dx + c of this simplex include 49 twin swaps, Aut(Paley(49)) and a
      non-square multiplier that exchanges the origin with the first column (order at least 2^49 * 4704), with
      controls; its mod-7 code has dimension 16.
  F7. Dimension formula checks for M_k(Gamma_0(N)), then INFO: the spaces holding the theta series, and the
      heuristic count of copies of Z^99 among the unimodular overlattices of m A_99 (Siegel main term).
  F8. The F6 formula in dimension n = 2p^2 + 1 when p^2 + 1 = 2 beta^2 (p = 1, 7, 41, 239): border beta, blocks
      ((p+1)/2) I + A and A - ((p-1)/2) I with A = Paley(p^2), gives V^T V = p^2 (I + J). Checked by exact
      group-ring arithmetic on (Z/p)^2 for p = 7, 41, 239 (n = 99, 3363, 114243).

Usage: python3 -I frey_objects.py        (about 6 s; writes nothing, prints the report)
"""
import collections
import itertools
import math
import random
import sys
from fractions import Fraction

import numpy as np

FAILS = []


def check(label, ok, detail=''):
    print(f'  [{"PASS" if ok else "FAIL"}] {label}' + (f'  ({detail})' if detail else ''))
    if not ok:
        FAILS.append(label)


def info(label):
    print(f'  [INFO] {label}')


# ---------------------------------------------------------------- shared helpers

def rank_mod(M, p):
    """Rank of an integer matrix modulo a prime p."""
    A = [[int(x) % p for x in row] for row in M]
    rank, rows, cols = 0, len(A), len(A[0])
    for c in range(cols):
        piv = next((r for r in range(rank, rows) if A[r][c]), None)
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        inv = pow(A[rank][c], p - 2, p)
        A[rank] = [x * inv % p for x in A[rank]]
        for r in range(rows):
            if r != rank and A[r][c]:
                f = A[r][c]
                A[r] = [(x - f * y) % p for x, y in zip(A[r], A[rank])]
        rank += 1
    return rank


def smith_valuations(M, p, K):
    """p-adic valuations of the Smith invariants of a square integer matrix, computed modulo p^K (a value K means
    'at least K'). Local Smith form: repeatedly pivot on an entry of least valuation."""
    mod = p ** K
    A = [[int(x) % mod for x in row] for row in M]
    n = len(A)

    def val(x):
        if x % mod == 0:
            return K
        v = 0
        while x % p == 0:
            x //= p
            v += 1
        return v

    out = []
    rows, cols = list(range(n)), list(range(n))
    while rows:
        best = None
        for r in rows:
            for c in cols:
                v = val(A[r][c])
                if best is None or v < best[0]:
                    best = (v, r, c)
                    if v == 0:
                        break
            if best is not None and best[0] == 0:
                break
        v, r0, c0 = best
        if v == K:
            out += [K] * len(rows)
            break
        out.append(v)
        piv = A[r0][c0]
        u = piv // p ** v                      # unit part
        uinv = pow(u, -1, mod)
        for r in rows:
            if r != r0 and A[r][c0] % mod:
                f = (A[r][c0] // p ** v) * uinv % mod   # A[r][c0] has valuation >= v
                A[r] = [(x - f * y) % mod for x, y in zip(A[r], A[r0])]
        rows.remove(r0)
        cols.remove(c0)
    return sorted(out)


def gf49():
    """F_49 = F_7[i], i^2 = -1; elements (a, b), index a + 7b. Returns elems, sub, squares."""
    p = 7
    elems = [(a, b) for b in range(p) for a in range(p)]

    def idx(e):
        return e[0] % p + p * (e[1] % p)

    def sub(x, y):
        return idx((elems[x][0] - elems[y][0], elems[x][1] - elems[y][1]))

    def mul(x, y):
        a, b = elems[x]
        c, d = elems[y]
        return idx((a * c - b * d, a * d + b * c))

    squares = {mul(x, x) for x in range(1, 49)}
    return elems, sub, squares


def paley49_seidel():
    """Seidel matrix of Paley(49): 0 diagonal, -1 on edges (differences that are nonzero squares), +1 otherwise."""
    elems, sub, squares = gf49()
    Q = np.ones((49, 49), dtype=np.int64)
    for x in range(49):
        for y in range(49):
            if x == y:
                Q[x, y] = 0
            elif sub(x, y) in squares:
                Q[x, y] = -1
    return Q, elems


def bordered(Q):
    n = Q.shape[0]
    C = np.zeros((n + 1, n + 1), dtype=np.int64)
    C[0, 1:] = 1
    C[1:, 0] = 1
    C[1:, 1:] = Q
    return C


def is_srg(A, k, lam, mu):
    n = A.shape[0]
    A2 = A @ A
    I = np.eye(n, dtype=bool)
    return bool((A == A.T).all() and (np.diag(A) == 0).all() and (A.sum(axis=1) == k).all()
                and (A2[(A == 1)] == lam).all() and (A2[(A == 0) & ~I] == mu).all())


# ---------------------------------------------------------------- F1

def class_minimum(s, k):
    """A_n with n + 1 = N = s^2. Minimum norm of the glue class k*s of A_n^*/A_n = Z/N: the minimum over x in Z^N
    with sum t = k s (mod N) of |x|^2 - t^2/N. For a fixed sum t = qN + r (0 <= r < N) the least |x|^2 is
    (N - r) q^2 + r (q + 1)^2 (balanced vector)."""
    N = s * s
    best = None
    for t in range(k * s - 6 * N, k * s + 6 * N + 1, N):
        q, r = divmod(t, N)
        val = Fraction((N - r) * q * q + r * (q + 1) * (q + 1)) - Fraction(t * t, N)
        if best is None or val < best:
            best = val
    return best


def part_F1():
    print('F1. The canonical lattice A_99^[10]')
    # the balanced-vector formula, by brute force at N = 4
    N = 4
    ok = True
    for t in range(-6, 7):
        brute = min(sum(x * x for x in v) for v in itertools.product(range(-4, 5), repeat=N) if sum(v) == t)
        q, r = divmod(t, N)
        ok &= brute == (N - r) * q * q + r * (q + 1) * (q + 1)
    check('least |x|^2 for x in Z^4 with sum t is (4 - r) q^2 + r (q + 1)^2, t = 4q + r (brute force, |t| <= 6)', ok)
    mins = [class_minimum(10, k) for k in range(1, 10)]
    check('glue classes k = 1..9 of A_99^[10] have minima k(10 - k) = 9, 16, 21, 24, 25, 24, 21, 16, 9',
          mins == [k * (10 - k) for k in range(1, 10)], f'{[int(m) for m in mins]}')
    # integrality, parity, determinant
    integral = all((10 * a) * (10 * b) % 100 == 0 for a in range(10) for b in range(10))
    detIJ = 1 + 99                                  # det(I + J) of order 99 (eigenvalues 1^98, 100)
    M = [[(2 if i == j else 1) for j in range(99)] for i in range(99)]
    # exact determinant by fraction-free elimination (Bareiss)
    A = [row[:] for row in M]
    prev = 1
    for kk in range(98):
        for i in range(kk + 1, 99):
            for j in range(kk + 1, 99):
                A[i][j] = (A[i][j] * A[kk][kk] - A[i][kk] * A[kk][j]) // prev
        prev = A[kk][kk]
    check('A_99 has Gram I + J with det 100 (exact elimination); the order-10 glue is integral (10a * 10b / 100 is an '
          'integer); index 10 gives det 100 / 10^2 = 1: unimodular; class k = 1 has odd minimum 9: odd',
          A[98][98] == detIJ and integral and mins[0] % 2 == 1)
    elems_order10 = [x for x in range(100) if (10 * x) % 100 == 0]
    check('Z/100 has exactly one subgroup of order 10, so A_99 has exactly one integral overlattice of index 10',
          len(elems_order10) == 10)
    roots = 100 * 99
    check('no vector of norm 1 (class 0 has minimum 2, the others >= 9); the norm-2 vectors are the 100 * 99 = 9900 '
          'roots e_a - e_b of A_99; so A_99 is not a sublattice of Z^99 (Z^99 would be that overlattice)',
          min(mins) == 9 and roots == 9900)
    s_with_unit = [s for s in range(2, 13) if any(class_minimum(s, k) == 1 for k in range(1, s))]
    check('n + 1 = s^2, s = 2..12: A_n^[s] has norm-1 vectors only for s = 2 (A_3^[2] = Z^3); for s = 3 it is '
          'A_8^[3] = E_8 (class minima 2, 2)', s_with_unit == [2]
          and [class_minimum(3, k) for k in (1, 2)] == [2, 2], f's with norm-1 vectors: {s_with_unit}')


# ---------------------------------------------------------------- F2

def part_F2():
    print('F2. The construction on srg(50,28,15,16) (it works) and on the mod-7 impostor (it does not)')
    Q, elems = paley49_seidel()
    C = bordered(Q)
    inT = np.array([elems[x][1] < 3 for x in range(49)])      # three parallel lines in a square direction
    a = np.concatenate(([-1], np.where(inT, -1, 1))).astype(np.int64)
    S = np.diag(a) @ C @ np.diag(a)
    I50, J50 = np.eye(50, dtype=np.int64), np.ones((50, 50), dtype=np.int64)
    A = (J50 - I50 - S) // 2
    check('S = D C D (C the Paley conference matrix of order 50, D = diag(-1, 1 - 2*1_T)) is the Seidel matrix of '
          'srg(50,28,15,16), and S^2 = 49 I', is_srg(A, 28, 15, 16) and (S @ S == 49 * I50).all())
    # Lambda = R Z^50 + 7 Z^50 with R = S/7: Gram of R Z^50 is S^T S / 49 = I, and R (S e_i) = 7 e_i
    check('R = S/7: the Gram matrix of R Z^50 is S^T S / 49 = I, and R(S e_i) = S^2 e_i / 7 = 7 e_i, so '
          'Lambda = R Z^50 + 7 Z^50 = R Z^50 is Z^50 with the frame of 100 norm-1 vectors +-R e_i',
          (S.T @ S == 49 * I50).all() and ((S @ S) // 7 == 7 * I50).all())
    g = rank_mod(S, 7)
    vals = smith_valuations(S, 7, 4)
    size_exp = sum(2 - min(v, 2) for v in vals)              # |rowspace(S) mod 49| = 7^size_exp
    selforth = not ((S @ S.T) % 49).any()
    check(f'Z/49 code D = rowspace(S) mod 49: self-orthogonal, Smith exponents 0^{g} 1^{50 - 2 * g} 2^{g}, '
          f'|D| = 7^50 = 49^25: self-dual of type 49^{g} 7^{50 - 2 * g} (g = rank_7 S = 16)',
          selforth and g == 16 and vals == [0] * g + [1] * (50 - 2 * g) + [2] * g and size_exp == 50,
          f'rank_7 = {g}, |D| = 7^{size_exp}')
    # the impostor: disjoint union srg(50,28,15,16) + Paley(49)
    U = np.zeros((99, 99), dtype=np.int64)
    U[:50, :50] = S
    U[:50, 50:] = 1
    U[50:, :50] = 1
    U[50:, 50:] = Q
    U2 = U @ U
    I49, J49 = np.eye(49, dtype=np.int64), np.ones((49, 49), dtype=np.int64)
    target = np.block([[49 * (I50 + J50), -7 * np.ones((50, 49), dtype=np.int64)],
                       [-7 * np.ones((49, 50), dtype=np.int64), 49 * (I49 + J49)]])
    check('impostor (srg(50,28,15,16) beside Paley(49), no edges between): S^2 = [[49(I+J), -7J], [-7J, 49(I+J)]], '
          'zero mod 7, not mod 49', (U2 == target).all() and not (U2 % 7).any() and bool((U2 % 49).any()))
    bad = int((U2 % 49 != 0).sum())
    check('so (1/7) S Z^99 has Gram entries -1/7 on the 2 * 50 * 49 cross pairs: Lambda is not integral, and the '
          'Z/49 code of the rows of S is not self-orthogonal. The canonical lattice exists exactly when S^2 = 0 mod 49',
          bad == 2 * 50 * 49 and bool(((U @ U.T) % 49).any()), f'{bad} entries of S^2 not divisible by 49')


# ---------------------------------------------------------------- F3

def part_F3():
    print('F3. Pseudo-simplices: 5 A_99 inside Z^99 from a Hadamard matrix of order 100')
    Q, _ = paley49_seidel()
    Jac = -Q                                                   # Jacobsthal matrix: chi(x - y)
    C = bordered(Jac)
    check('Jacobsthal-bordered conference matrix of order 50: symmetric, C^2 = 49 I',
          (C == C.T).all() and (C @ C == 49 * np.eye(50, dtype=np.int64)).all())
    A2 = np.array([[1, 1], [1, -1]], dtype=np.int64)
    B2 = np.array([[1, -1], [-1, -1]], dtype=np.int64)
    H = np.kron(C, A2) + np.kron(np.eye(50, dtype=np.int64), B2)
    check('Paley II: H = C (x) [[1,1],[1,-1]] + I (x) [[1,-1],[-1,-1]] is a Hadamard matrix of order 100',
          set(np.unique(H).tolist()) == {-1, 1} and (H @ H.T == 100 * np.eye(100, dtype=np.int64)).all())
    H = np.diag(H[:, 0]) @ H
    H = H @ np.diag(H[0, :])
    core = H[1:, 1:]
    N = (np.ones((99, 99), dtype=np.int64) - core) // 2
    I99, J99 = np.eye(99, dtype=np.int64), np.ones((99, 99), dtype=np.int64)
    one = np.ones(99, dtype=np.int64)
    check('normalized core H\': N = (J - H\')/2 is a 0/1 matrix with N^T N = 25(I + J) and N 1 = N^T 1 = 50 * 1 '
          '(a symmetric 2-(99,50,25) design): the columns and 0 form a regular 99-simplex in Z^99 with squared edge 50',
          set(np.unique(N).tolist()) == {0, 1} and (N.T @ N == 25 * (I99 + J99)).all()
          and (N @ one == 50).all() and (N.T @ one == 50).all())
    check('the divisibility lemma does not apply at m = 5 (5 divides s = 10), yet N 1 = 50 * 1 = 0 (mod 10) here',
          ((N @ one) % 10 == 0).all())


# ---------------------------------------------------------------- F4

def vectors_of_norm(n, norm, bound=None):
    b = bound if bound is not None else math.isqrt(norm)
    out = []

    def rec(prefix, left, k):
        if k == 0:
            if left == 0:
                out.append(tuple(prefix))
            return
        r = math.isqrt(left)
        for x in range(-min(r, b), min(r, b) + 1):
            rec(prefix + [x], left - x * x, k - 1)

    rec([], norm, n)
    return out


def part_F4():
    print('F4. The divisibility lemma V 1 = 0 (mod primes of s) on small cases')
    # n = 3 (s = 2), m odd: all ordered triples of columns
    tot, ok = 0, True
    for m in (1, 3, 5, 7, 9, 11):
        vs = vectors_of_norm(3, 2 * m * m)
        nb = {v: [w for w in vs if sum(x * y for x, y in zip(v, w)) == m * m] for v in vs}
        cnt = 0
        for v1 in vs:
            for v2 in nb[v1]:
                for v3 in nb[v1]:
                    if sum(x * y for x, y in zip(v2, v3)) == m * m:
                        cnt += 1
                        ok &= all((x + y + z) % 2 == 0 for x, y, z in zip(v1, v2, v3))
        tot += cnt
    check('n = 3, m = 1, 3, 5, 7, 9, 11: every V with V^T V = m^2 (I + J) has V 1 = 0 (mod 2) (exhaustive)', ok and tot > 0,
          f'{tot} solutions')
    # n = 8, m = 1: no solutions (A_8 is not in Z^8 because A_8^[3] = E_8 has no norm-1 vectors)
    vs = vectors_of_norm(8, 2)
    idx = {v: i for i, v in enumerate(vs)}
    nbr = [0] * len(vs)
    for i, v in enumerate(vs):
        for j, w in enumerate(vs):
            if sum(x * y for x, y in zip(v, w)) == 1:
                nbr[i] |= 1 << j
    found = [0]

    def clique(cands, size):
        if size == 8:
            found[0] += 1
            return
        while cands:
            j = cands.bit_length() - 1
            cands &= ~(1 << j)
            clique(cands & nbr[j], size + 1)
            if found[0]:
                return

    clique((1 << len(vs)) - 1, 0)
    check('n = 8, m = 1: no 8 roots of Z^8 with Gram I + J (exhaustive clique search over the 112 vectors of norm 2)',
          found[0] == 0 and len(vs) == 112)
    # n = 8, m = 2: random solutions, lemma says V 1 = 0 (mod 3)
    vs = np.array(vectors_of_norm(8, 8), dtype=np.int64)
    rng = random.Random(7)
    sols, attempts = set(), 0
    while len(sols) < 300 and attempts < 200000:
        attempts += 1
        chosen = [rng.randrange(len(vs))]
        cand = np.flatnonzero(vs @ vs[chosen[0]] == 4)
        while len(chosen) < 8 and len(cand):
            j = int(cand[rng.randrange(len(cand))])
            chosen.append(j)
            cand = cand[vs[cand] @ vs[j] == 4]
        if len(chosen) == 8:
            sols.add(frozenset(chosen))
    ok = all((vs[list(c)].sum(axis=0) % 3 == 0).all() for c in sols)
    check('n = 8, m = 2: every one of 300 random solutions of V^T V = 4 (I + J) has V 1 = 0 (mod 3)',
          ok and len(sols) == 300, f'{len(sols)} distinct solutions in {attempts} attempts')


# ---------------------------------------------------------------- F5: group rings

def part_F5():
    print('F5. No V with V^T V = 49 (I + J) is invariant under a regular group of order 99')
    # --- Z[w] (w = cube root of 1) as pairs (a, b) = a + b w
    def mul(x, y):
        a, b = x
        c, d = y
        return (a * c - b * d, a * d + b * c - b * d)

    def add(x, y):
        return (x[0] + y[0], x[1] + y[1])

    def neg(x):
        return (-x[0], -x[1])

    def conj(x):
        return (x[0] - x[1], -x[1])

    W = [(1, 0), (0, 1), (-1, -1)]
    units = W + [neg(u) for u in W]
    pi2, pib2, seven = (8, 5), (3, -5), (7, 0)
    check('in Z[w]: (3 + w)^2 = 8 + 5w and (2 - w)^2 = 3 - 5w have norm 49, 3 + w has norm 7, and their sum is 11',
          mul((3, 1), (3, 1)) == pi2 and mul((2, -1), (2, -1)) == pib2 and add(pi2, pib2) == (11, 0)
          and 9 - 3 + 1 == 7)
    check('7 has order 10 modulo 11 (so 3 + w and 2 - w stay prime in Q(zeta_33)), and 7^3 = 343 has order 10 modulo 11 '
          '(so the primes of Z[zeta_9] over 7 stay prime in Q(zeta_99))',
          [k for k in range(1, 11) if pow(7, k, 11) == 1][0] == 10 and [k for k in range(1, 11) if pow(343, k, 11) == 1][0] == 10)
    # all X in Z[w][C11] with X X* = 49: classified by (X at trivial char, X at a nontrivial char) up to the congruence
    opts3 = []
    for u in units:
        for b in range(11):
            for al in (pi2, pib2, seven):
                X = [(0, 0)] * 11
                X[b] = mul(u, al)
                opts3.append(tuple(X))
            for al in (pib2, pi2):
                X = [u] * 11
                X[b] = add(u, neg(mul(u, al)))
                opts3.append(tuple(X))

    def unitary3(X):
        P = [(0, 0)] * 11
        for i in range(11):
            for j in range(11):
                P[(i - j) % 11] = add(P[(i - j) % 11], mul(X[i], conj(X[j])))
        return P[0] == (49, 0) and all(p == (0, 0) for p in P[1:])

    check('the 330 elements X of Z[w][C11] with X X* = 49 (monomials, and u(H - pi^2 y^b), u(H - pibar^2 y^b)): '
          'distinct, and each satisfies X X* = 49 exactly', len(set(opts3)) == 330 and all(unitary3(X) for X in opts3))

    aug_target = tuple(0 if j == 0 else 7 for j in range(11) for _ in range(9))   # aug(V) = 7(H - 1)
    aug_control = tuple(7 if j == 0 else 0 for j in range(11) for _ in range(9))  # aug(V) = 7 (V V* = 49)

    # --- K = (Z/3)^2: four orbit representatives of nontrivial characters
    Kel = [(x, y) for x in range(3) for y in range(3)]
    reps = [(1, 0), (0, 1), (1, 1), (1, 2)]

    def contrib(rep, X):
        v = []
        for j in range(11):
            for (x, y) in Kel:
                z = mul(W[(-(rep[0] * x + rep[1] * y)) % 3], X[j])
                v.append((2 * z[0] - z[1]) % 9)
        return np.array(v, dtype=np.int64)

    Cs = [np.array([contrib(r, X) for X in opts3]) for r in reps]
    left = collections.defaultdict(int)
    for i1 in range(len(opts3)):
        Ssum = (Cs[0][i1][None, :] + Cs[1]) % 9
        for row in Ssum:
            left[row.tobytes()] += 1

    def count(aug):
        tgt = (-np.array(aug, dtype=np.int64)) % 9
        n = 0
        for i3 in range(len(opts3)):
            R = (tgt[None, :] - Cs[2][i3][None, :] - Cs[3]) % 9
            for row in R:
                n += left.get(row.tobytes(), 0)
        return n

    nc, nt = count(aug_control), count(aug_target)
    check('G = (Z/3)^2 x C11, control V V* = 49: solutions exist (meet in the middle over the 330^4 choices)', nc > 0,
          f'{nc} solutions')
    check('G = (Z/3)^2 x C11, target V V* = 49 + 49 G: no solution', nt == 0, f'{nt} solutions')

    # --- K = Z/9: order-3 characters (values in Z[w]) and order-9 characters (values in Z[zeta_9])
    def red(c):
        c = list(c) + [0] * max(0, 6 - len(c))
        for k in range(len(c) - 1, 5, -1):
            if c[k]:
                a_ = c[k]
                c[k] = 0
                c[k - 3] -= a_
                c[k - 6] -= a_
        return tuple(c[:6])

    def zmul(x, y):
        c = [0] * 11
        for i, p in enumerate(x):
            if p:
                for j, q in enumerate(y):
                    if q:
                        c[i + j] += p * q
        return red(c)

    def zadd(x, y):
        return tuple(p + q for p, q in zip(x, y))

    def zneg(x):
        return tuple(-p for p in x)

    def zpow(k):
        c = [0] * 9
        c[k % 9] = 1
        return red(c)

    def sig(x, t):
        c = [0] * 9
        for k, p in enumerate(x):
            c[(k * t) % 9] += p
        return red(c)

    def zconj(x):
        return sig(x, 8)

    def znorm(x):
        p = x
        for t in (2, 4, 5, 7, 8):
            p = zmul(p, sig(x, t))
        assert all(q == 0 for q in p[1:])
        return p[0]

    def trace(x):
        return 6 * x[0] - 3 * x[3]

    ONE, Z0 = zpow(0), (0,) * 6
    FORTYNINE = (49, 0, 0, 0, 0, 0)
    pi9 = next(c for c in itertools.product(range(-2, 3), repeat=6) if any(c) and znorm(c) == 343)
    pp = zmul(pi9, zconj(pi9))
    eps = tuple(x // 7 for x in pp)
    inv = ONE
    for t in (2, 4, 5, 7, 8):
        inv = zmul(inv, sig(eps, t))
    inv = tuple(x * znorm(eps) for x in inv)
    A9 = zmul(zmul(pi9, pi9), inv)
    A9b = zconj(A9)
    check('Z[zeta_9]: pi_9 of norm 343 generates a prime over 7; pi_9 pibar_9 = 7 eps with eps a unit; '
          'alpha = pi_9^2 / eps satisfies alpha alphabar = 49',
          all(x % 7 == 0 for x in pp) and abs(znorm(eps)) == 1 and zmul(inv, eps) == ONE
          and zmul(A9, zconj(A9)) == FORTYNINE, f'pi_9 = {pi9}, eps = {eps}')
    roots9 = [zpow(k) for k in range(9)] + [zneg(zpow(k)) for k in range(9)]
    S54 = [zmul(r, t) for r in roots9 for t in ((7, 0, 0, 0, 0, 0), A9, A9b)]
    pairs = [(w0, w1) for w0 in S54 for w1 in S54 if all(x % 11 == 0 for x in zadd(w0, zneg(w1)))]
    X9 = set()
    for (w0, w1) in pairs:
        h = tuple(x // 11 for x in zadd(w0, zneg(w1)))
        for b in range(11):
            X = [h] * 11
            X[b] = zadd(h, w1)
            X9.add(tuple(X))
    X9 = list(X9)

    def unitary9(X):
        P = [Z0] * 11
        for i in range(11):
            for j in range(11):
                P[(i - j) % 11] = zadd(P[(i - j) % 11], zmul(X[i], zconj(X[j])))
        return P[0] == FORTYNINE and all(p == Z0 for p in P[1:])

    check('the elements X of Z[zeta_9][C11] with X X* = 49: 54 values at the trivial character, 990 elements in all, '
          'each with X X* = 49 exactly', len(set(S54)) == 54 and len(X9) == 990 and all(unitary9(X) for X in X9))
    w_, w2_ = zpow(3), zpow(6)

    def emb(x):
        return zadd(tuple(x[0] * q for q in ONE), tuple(x[1] * q for q in w_))

    def vec3(X):
        return tuple((trace(zmul(zpow(-3 * g), emb(X[j]))) // 3) % 9 for j in range(11) for g in range(9))

    def vec9(X):
        return tuple(trace(zmul(zpow(-g), X[j])) % 9 for j in range(11) for g in range(9))

    T3 = collections.defaultdict(int)
    for X in opts3:
        T3[vec3(X)] += 1

    def count9(aug):
        n = 0
        for X in X9:
            v = vec9(X)
            n += T3.get(tuple((-a_ - x) % 9 for a_, x in zip(aug, v)), 0)
        return n

    nc9, nt9 = count9(aug_control), count9(aug_target)
    check('G = Z/99 (= Z/9 x C11), control V V* = 49: solutions exist', nc9 > 0, f'{nc9} solutions')
    check('G = Z/99, target V V* = 49 + 49 G: no solution', nt9 == 0, f'{nt9} solutions')
    sylow = {p: [d for d in range(1, 100) if (99 // p ** e) % d == 0 and d % p == 1] for p, e in ((3, 2), (11, 1))}
    check('Sylow: the numbers of Sylow 3- and 11-subgroups of a group of order 99 can only be 1, so every such group '
          'is (order 9) x (order 11), abelian: Z/99 or (Z/3)^2 x C11, the two cases above. No regular group of order '
          '99 acts on a solution V', sylow == {3: [1], 11: [1]}, f'{sylow}')


# ---------------------------------------------------------------- F6: Paley 1 + 49 + 49 ansatz

def latin_square_graph(classes):
    """Adjacency of the net graph on AG(2,7) whose lines are those of the given parallel classes (0..7)."""
    dirs = [(1, s) for s in range(7)] + [(0, 1)]
    D = {((t * dirs[c][0]) % 7, (t * dirs[c][1]) % 7) for c in classes for t in range(1, 7)}
    pts = [(a, b) for a in range(7) for b in range(7)]
    return np.array([[int(((y[0] - x[0]) % 7, (y[1] - x[1]) % 7) in D) for y in pts] for x in pts], dtype=np.int64)


def seven_simplex(A):
    """V = [[0, 5 1^T, 5 1^T], [1, 4I + A, A - 3I], [1, A - 3I, 4I + A]] for a 49-vertex adjacency matrix A."""
    I49, one = np.eye(49, dtype=np.int64), np.ones((49, 1), dtype=np.int64)
    return np.vstack([np.hstack([np.zeros((1, 1), dtype=np.int64), 5 * one.T, 5 * one.T]),
                      np.hstack([one, 4 * I49 + A, A - 3 * I49]),
                      np.hstack([one, A - 3 * I49, 4 * I49 + A])])


def part_F6():
    print('F6. The 1 + 49 + 49 ansatz: blocks x0 I + x1 A + x2 B in the Bose-Mesner algebra of Paley(49)')
    Q, elems = paley49_seidel()
    I49, J49 = np.eye(49, dtype=np.int64), np.ones((49, 49), dtype=np.int64)
    A = (J49 - I49 - Q) // 2
    B = J49 - I49 - A
    check('Paley(49): A^2 = 24I + 11A + 12B, AB = 12A + 12B, B^2 = 24I + 12A + 11B; the integer matrices of the '
          'algebra are exactly x0 I + x1 A + x2 B with x in Z^3',
          (A @ A == 24 * I49 + 11 * A + 12 * B).all() and (A @ B == 12 * A + 12 * B).all()
          and (B @ B == 24 * I49 + 12 * A + 11 * B).all())

    def mul(x, y):
        return (x[0] * y[0] + 24 * x[1] * y[1] + 24 * x[2] * y[2],
                x[0] * y[1] + x[1] * y[0] + 11 * x[1] * y[1] + 12 * (x[1] * y[2] + x[2] * y[1]) + 12 * x[2] * y[2],
                x[0] * y[2] + x[2] * y[0] + 12 * x[1] * y[1] + 12 * (x[1] * y[2] + x[2] * y[1]) + 11 * x[2] * y[2])

    def add(x, y):
        return tuple(p + q for p, q in zip(x, y))

    def cs(x):                                       # column sum
        return x[0] + 24 * x[1] + 24 * x[2]

    def search(t):
        """All V = [[al, be 1^T, ga 1^T], [de 1, X11, X12], [ep 1, X21, X22]] with V^T V = 49 I + t J.
        Every column has norm 49 + t, so x0^2 + 24 x1^2 + 24 x2^2 <= 49 + t: the enumeration is complete."""
        nmax = 49 + t
        els = [(a, b, c) for a in range(-10, 11) for b in range(-2, 3) for c in range(-2, 3)
               if a * a + 24 * b * b + 24 * c * c <= nmax]
        cols = []
        for X1 in els:
            for X2 in els:
                for be in range(-10, 11):
                    if (X1[0] ** 2 + 24 * X1[1] ** 2 + 24 * X1[2] ** 2 + X2[0] ** 2 + 24 * X2[1] ** 2
                            + 24 * X2[2] ** 2 + be * be != nmax):
                        continue
                    if add(mul(X1, X1), mul(X2, X2)) == (49 + t - be * be, t - be * be, t - be * be):
                        cols.append((be, X1, X2))
        corners = [(al, de, ep) for al in range(-10, 11) for de in range(-1, 2) for ep in range(-1, 2)
                   if al * al + 49 * de * de + 49 * ep * ep == nmax]
        sols = []
        for (be, X11, X21) in cols:
            for (ga, X12, X22) in cols:
                if add(mul(X11, X12), mul(X21, X22)) != (t - be * ga,) * 3:
                    continue
                for al, de, ep in corners:
                    if (al * be + de * cs(X11) + ep * cs(X21) == t and al * ga + de * cs(X12) + ep * cs(X22) == t):
                        sols.append((al, be, ga, de, ep, X11, X12, X21, X22))
        return len(cols), sols

    nc, sc = search(0)
    check('control (target 49 I): the ansatz finds solutions (e.g. 7 I)', len(sc) > 0,
          f'{nc} column blocks, {len(sc)} solutions')
    nt, st = search(49)
    check('target 49 (I + J): the ansatz has solutions (exhaustive over the integral algebra)', len(st) > 0,
          f'{nt} column blocks, {len(st)} solutions')
    pm = {-1, 1}
    seidel = [s for s in st if s[0] == 0 and s[1] == s[3] and s[2] == s[4] and {s[1], s[2]} <= pm
              and s[6] == s[7] and s[5][0] == 0 and s[8][0] == 0 and {s[5][1], s[5][2], s[8][1], s[8][2]} <= pm
              and set(s[6]) <= pm]
    check('none of these solutions is a Seidel matrix (symmetric, 0 on the diagonal, +-1 elsewhere), consistent with '
          'the known fact that a 99-graph has no automorphism of order 7', len(seidel) == 0, f'{len(seidel)}')
    info(f'largest entry of each solution: {sorted({max(abs(v) for v in (*s[:5], *s[5], *s[6], *s[7], *s[8])) for s in st})} '
         '(Theorem 4.4: entries in {0, +-1} would be a 99-graph)')
    target = 49 * (np.eye(99, dtype=np.int64) + np.ones((99, 99), dtype=np.int64))
    V = seven_simplex(A)
    P = np.hstack([np.zeros((99, 1), dtype=np.int64), V])
    G = P.T @ P
    d2 = {int(G[i, i] + G[j, j] - 2 * G[i, j]) for i in range(100) for j in range(i + 1, 100)}
    check('explicit solution V = [[0, 5 1^T, 5 1^T], [1, 4I + A, A - 3I], [1, A - 3I, 4I + A]] (A = Paley(49)): '
          'V^T V = 49 (I + J), and 0 with the 99 columns of V is a regular 99-simplex in Z^99 with squared edge 98',
          np.array_equal(V.T @ V, target) and d2 == {98}, f'squared edges {sorted(d2)}')
    # Proposition 4.6(b): symmetries x -> Px + c (P a signed permutation, c integral) of the simplex of V
    M = P                                                # the 100 vertices (origin and the columns of V) as columns
    verts = [tuple(col) for col in M.T.tolist()]
    where = {x: i for i, x in enumerate(verts)}

    def image(D, c):
        return [tuple(col) for col in (D @ M + c[:, None]).T.tolist()]

    def symmetric(D, c):
        return set(image(D, c)) == set(verts)

    def f49(e):
        return e[0] % 7 + 7 * (e[1] % 7)

    def fmul(x, y):
        (a, b), (c, d) = elems[x], elems[y]
        return f49((a * c - b * d, a * d + b * c))

    def fadd(x, y):
        return f49((elems[x][0] + elems[y][0], elems[x][1] + elems[y][1]))

    def halves(s, sign):                                 # act by s on both halves of F_49, with a sign
        D = np.zeros((99, 99), dtype=np.int64)
        D[0, 0] = 1
        for x in range(49):
            D[1 + s[x], 1 + x] = D[50 + s[x], 50 + x] = sign
        return D

    def swap(i, j):
        D = np.eye(99, dtype=np.int64)
        D[[i, j]] = D[[j, i]]
        return D

    def order(x):
        k, y = 1, x
        while y != f49((1, 0)):
            y, k = fmul(y, x), k + 1
        return k

    def closure(gens):
        G, todo = {tuple(range(49))}, [tuple(range(49))]
        while todo:
            g = todo.pop()
            for s in gens:
                h = tuple(s[g[x]] for x in range(49))
                if h not in G:
                    G.add(h)
                    todo.append(h)
        return len(G)

    zero, v0 = np.zeros(99, dtype=np.int64), V[:, 0]
    w = next(x for x in range(1, 49) if order(x) == 48)                       # a primitive element of F_49
    paley = [[fadd(x, f49((1, 0))) for x in range(49)], [fadd(x, f49((0, 1))) for x in range(49)],
             [fmul(x, fmul(w, w)) for x in range(49)], [f49((elems[x][0], -elems[x][1])) for x in range(49)]]
    nonsq = [fmul(x, w) for x in range(49)]
    syms = [(swap(1 + v, 50 + v), zero) for v in range(49)] + [(halves(s, 1), zero) for s in paley] \
        + [(halves(nonsq, -1), v0)]
    check('Proposition 4.6(b): the 49 twin swaps (exchange coordinates (1, v) and (2, v)) are symmetries of the '
          'simplex; rows (1, v) and (2, v) of V differ only in columns (1, v), (2, v), by +-7',
          all(symmetric(D, c) for D, c in syms[:49])
          and all(sorted(np.nonzero(V[1 + v] - V[50 + v])[0].tolist()) == [1 + v, 50 + v]
                  and sorted((V[1 + v] - V[50 + v])[[1 + v, 50 + v]].tolist()) == [-7, 7] for v in range(49)))
    check('the translations by 1 and i, multiplication by the square w^2 and the Frobenius, acting on both halves, '
          'are symmetries; they generate Aut(Paley(49)) of order 2352',
          all(symmetric(D, c) for D, c in syms[49:53]) and closure(paley) == 2352, f'order {closure(paley)}')
    orbit = {i: {i} for i in range(100)}
    for D, c in syms:
        for i, y in enumerate(image(D, c)):
            j = where[y]
            if orbit[i] is not orbit[j]:
                merged = orbit[i] | orbit[j]
                for k in merged:
                    orbit[k] = merged
    sizes = sorted({id(o): len(o) for o in orbit.values()}.values())
    check('x -> Dx + v0, with D = multiplication by a non-square on F_49 and -1 on both halves, v0 the first column, '
          'is a symmetry exchanging the origin with v0; with the rest, the action on F_49 is AGammaL(1, 49) of order '
          '4704, so the symmetry group has order at least 2^49 * 4704; orbits on the 100 vertices have sizes 2 and 98',
          symmetric(*syms[-1]) and image(*syms[-1])[0] == verts[1] and closure(paley + [nonsq]) == 4704
          and sizes == [2, 98], f'order >= {2 ** 49 * 4704}, orbit sizes {sizes}')
    check('controls: multiplication by a non-square without the sign and translation, and the exchange of '
          'coordinates (1, 0) and (1, 1), are not symmetries',
          not symmetric(halves(nonsq, 1), zero) and not symmetric(swap(1, 2), zero))
    check('mod 7 the rows (1, v) and (2, v) of V coincide (x + y = 7), and the mod-7 code of V has dimension 16, '
          'below the window 26 <= g <= 44 of a 99-graph (CODE99.md)',
          not ((V[1:50] - V[50:]) % 7).any() and rank_mod(V, 7) == 16, f'rank {rank_mod(V, 7)}')
    ok4 =np.array_equal(seven_simplex(latin_square_graph([0, 1, 2, 3])).T @ seven_simplex(latin_square_graph([0, 1, 2, 3])), target)
    ok3 = np.array_equal(seven_simplex(latin_square_graph([0, 1, 2])).T @ seven_simplex(latin_square_graph([0, 1, 2])), target)
    check('the same formula works for any srg(49, 24, 11, 12): yes for the net graph L_4(7); no for L_3(7) (degree 18)',
          ok4 and not ok3)
    # Remark 4.5: why the shape cannot reach entries +-1. The special row is constant (be, ga) on the two orbits.
    corners = [(al, de, ep) for al in range(-10, 11) for de in (-1, 0, 1) for ep in (-1, 0, 1)
               if al * al + 49 * (de * de + ep * ep) == 98]
    sq2 = {n: [(a, b) for a in range(-50, 51) for b in range(-50, 51) if a * a + b * b == n] for n in range(0, 2451)}
    avg = set()
    for be, ga in itertools.product(range(-7, 8), repeat=2):
        for (x11, x21), (x12, x22) in itertools.product(sq2[2450 - 49 * be * be], sq2[2450 - 49 * ga * ga]):
            if 49 * be * ga + x11 * x12 + x21 * x22 == 2401:
                avg |= {(abs(be), abs(ga)) for al, de, ep in corners
                        if al * be + de * x11 + ep * x21 == 49 and al * ga + de * x12 + ep * x22 == 49}
    check('averaged (trivial-character) equations of the 1 + 49 + 49 shape: the special row is constant on each '
          'orbit, and its two constants can only be (5, 5) or (3, 4) up to order and sign; (1, 1) is impossible',
          avg == {(5, 5), (3, 4), (4, 3)}, f'{sorted(avg)}')
    pts = [(a, b) for a in range(7) for b in range(7)]
    dirs = [(1, s) for s in range(7)] + [(0, 1)]
    def line(c, o):                                  # the affine line through o in direction c
        return {((o[0] + s * dirs[c][0]) % 7, (o[1] + s * dirs[c][1]) % 7) for s in range(7)}

    def general(ls, avoid_origin):                   # no three concurrent (and none through 0 if asked)
        cnt = collections.Counter(q for l in ls for q in l)
        return max(cnt.values()) <= 2 and not (avoid_origin and cnt[(0, 0)])
    L0 = next(ls for o in itertools.product(pts[1:], repeat=4)
              for ls in [[line(c, o[c]) for c in range(4)]] if general(ls, True))
    L1 = next(ls for o in itertools.product(pts, repeat=4)
              for ls in [[line(4 + c, o[c]) for c in range(4)]] if general(ls, False))
    m0 = {q: sum(q in l for l in L0) for q in pts}
    m1 = {q: 1 - sum(q in l for l in L1) for q in pts}
    circ = lambda f: np.array([[f[((y[0] - x[0]) % 7, (y[1] - x[1]) % 7)] for y in pts] for x in pts], dtype=np.int64)
    one = np.ones((49, 1), dtype=np.int64)
    W = np.vstack([np.hstack([np.zeros((1, 1), dtype=np.int64), 5 * one.T, 5 * one.T]),
                   np.hstack([one, circ(m0), circ(m1)]), np.hstack([one, circ(m1), circ(m0)])])
    rows = sorted(set((W * W).sum(1).tolist()))
    check('lines version (group ring of Z/2 x (Z/7)^2): four lines from four parallel classes minus the other four, '
          'in general position, give V^T V = 49 (I + J) with zero diagonal and every entry outside the special row in '
          '{-1, 0, 1, 2}; row norms are 2450 for the special row and 74 for the others (a graph needs 98 for all)',
          np.array_equal(W.T @ W, target) and not np.diag(W).any()
          and set(W[1:].flatten().tolist()) <= {-1, 0, 1, 2} and rows == [74, 2450], f'row norms {rows}')
    half = Fraction(7, 2), Fraction(1, 2), Fraction(-1, 2)
    check('the block 4I + A is (7/2) I + (1/2) J - (1/2) Q: half-integral in the basis I, J, Q, which is why the '
          'earlier version of this search (integer a I + b J + c Q only) wrongly reported no solution',
          all(4 * I49[i, j] + A[i, j] == half[0] * I49[i, j] + half[1] * J49[i, j] + half[2] * Q[i, j]
              for i in range(49) for j in range(49)))


# ---------------------------------------------------------------- F7

def phi(n):
    return sum(1 for x in range(1, n + 1) if math.gcd(x, n) == 1)


def dim_Mk(N, k):
    """dim M_k(Gamma_0(N)) for even k >= 4 (genus formula; trivial character)."""
    ps = [p for p in range(2, N + 1) if N % p == 0 and all(p % q for q in range(2, p))]
    mu = N
    for p in ps:
        mu = mu * (p + 1) // p

    def kron(a, p):                      # Kronecker symbol (a / p) for p prime, a in {-1, -3, -4}
        if p == 2:
            return 0 if a % 2 == 0 else (1 if a % 8 in (1, 7) else -1)
        r = pow(a % p, (p - 1) // 2, p)
        return 0 if r == 0 else (1 if r == 1 else -1)

    nu2 = 0 if N % 4 == 0 else math.prod(1 + kron(-4, p) for p in ps)
    nu3 = 0 if N % 9 == 0 else math.prod(1 + kron(-3, p) for p in ps)
    cusps = sum(phi(math.gcd(d, N // d)) for d in range(1, N + 1) if N % d == 0)
    g = 1 + Fraction(mu, 12) - Fraction(nu2, 4) - Fraction(nu3, 3) - Fraction(cusps, 2)
    assert g.denominator == 1
    return int((k - 1) * (g - 1) + (k // 4) * nu2 + (k // 3) * nu3 + (k // 2) * cusps)


def log10_lagrangians(p, r):
    """log10 of the number of unimodular Z_p-lattices M with pU in M in U/p (U unimodular of rank 2r + 1, p odd):
    sum over k of (totally isotropic k-subspaces of F_p^{2r+1}) * p^{k(k-1)/2}."""
    total = 0
    for k in range(r + 1):
        num, den = 1, 1
        for i in range(k):
            num *= p ** (2 * (r - i)) - 1
            den *= p ** (i + 1) - 1
        total += num // den * p ** (k * (k - 1) // 2)
    return math.log10(total)


def part_F7():
    print('F7. Modular-form dimensions and a heuristic count')
    known = {(1, 12): 2, (1, 24): 3, (2, 4): 2, (2, 8): 3, (7, 4): 3, (11, 4): 4, (11, 6): 6}
    got = {nk: dim_Mk(*nk) for nk in known}
    check('dimension formula reproduces dim M_12(SL_2 Z) = 2, M_24(SL_2 Z) = 3, M_4(Gamma_0(2)) = 2, '
          'M_8(Gamma_0(2)) = 3, M_4(Gamma_0(7)) = 3, M_4(Gamma_0(11)) = 4, M_6(Gamma_0(11)) = 6', got == known, f'{got}')
    check('for N = 7 it is 1 + 2 floor(k/3) for every even k from 4 to 40',
          all(dim_Mk(7, k) == 1 + 2 * (k // 3) for k in range(4, 41, 2)))
    info(f'theta series of the rank-52 and rank-64 level-7 gluings lie in M_26(Gamma_0(7)) and M_32(Gamma_0(7)), of '
         f'dimensions {dim_Mk(7, 26)} and {dim_Mk(7, 32)}; that of Lambda_s (rank 44, even, level dividing 63, square '
         f'determinant) in M_22(Gamma_0(63)), of dimension {dim_Mk(63, 22)}')
    # heuristic: expected number of overlattices of m A_99 isometric to Z^99 ~ N_ov / (mass * |O(Z^99)|)
    n = 99
    logmass = (math.log10(2) - n * (n + 1) / 4 * math.log10(math.pi)
               + sum(math.lgamma(j / 2) for j in range(1, n + 1)) / math.log(10)
               + sum(math.log10(sum(1 / t ** (2 * i) for t in range(1, 2000))) for i in range(1, 50)))
    logO = n * math.log10(2) + math.lgamma(n + 1) / math.log(10)
    info(f'Siegel main term of the mass of the genus of I_99: about 10^{logmass:.0f}; |O(Z^99)| = 2^99 99! = '
         f'10^{logO:.1f}')
    for m in (1, 3, 7):
        lov = 0.0 if m == 1 else log10_lagrangians(m, 49)
        info(f'm = {m}: unimodular overlattices of m A_99: 10^{lov:.0f}; expected number isometric to Z^99 about '
             f'10^{lov - logmass - logO:.0f} (heuristic; 2-adic factors ignored)')
    info('for comparison: 5 A_99 is in Z^99 (F3) and A_99 is not (F1), consistent with the heuristic signs')
    info('and 7 A_99 is in Z^99 (F6, F8), as the estimate 10^509 predicts')


# ---------------------------------------------------------------- F8: the family n = 2p^2 + 1

def part_F8():
    print('F8. The same formula in dimension n = 2p^2 + 1 whenever p^2 + 1 = 2 beta^2 (p = 1, 7, 41, 239, ...)')
    pell = [p for p in range(1, 300, 2) if math.isqrt((p * p + 1) // 2) ** 2 * 2 == p * p + 1]
    check('odd p < 300 with (p^2 + 1)/2 a square: exactly 1, 7, 41, 239 (for any other p the border entry beta is '
          'not an integer, so the formula gives nothing)', pell == [1, 7, 41, 239], f'{pell}')
    V1 = np.array([[0, 1, 1], [1, 1, 0], [1, 0, 1]], dtype=np.int64)
    check('p = 1: V = [[0,1,1],[1,1,0],[1,0,1]] has V^T V = I + J (A_3 inside Z^3)',
          np.array_equal(V1.T @ V1, np.eye(3, dtype=np.int64) + 1))
    T3, sols3, graphs3 = np.eye(3, dtype=np.int64) + 1, 0, 0
    for vals in itertools.product((-1, 0, 1), repeat=9):
        V = np.array(vals, dtype=np.int64).reshape(3, 3)
        if not np.array_equal(V.T @ V, T3):
            continue
        sols3 += 1
        zr, zc = np.nonzero(V == 0)
        if sorted(zr.tolist()) == [0, 1, 2] and sorted(zc.tolist()) == [0, 1, 2]:
            P = np.zeros((3, 3), dtype=np.int64)
            P[zc, zr] = 1                                                        # move each zero to the diagonal
            C = np.diag(np.sign((V @ P).sum(1))) @ (V @ P)
            graphs3 += int(np.array_equal(C, C.T) and not np.diag(C).any())
    check('Theorem 4.4 at p = 1, exhaustive: every V in {0, +-1}^(3x3) with V^T V = I + J has one zero per row and '
          'column and becomes a symmetric Seidel matrix after moving the zeros to the diagonal and fixing row signs',
          sols3 > 0 and graphs3 == sols3, f'{sols3} solutions, {graphs3} graphs')
    for p in (7, 41, 239):
        beta, N = math.isqrt((p * p + 1) // 2), p * p
        r = next(r for r in range(2, p) if pow(r, (p - 1) // 2, p) == p - 1)     # F_{p^2} = F_p[sqrt r]
        D = np.zeros((p, p), dtype=np.int64)                                     # nonzero squares, (u, v) = u + v sqrt r
        for a in range(p):
            for b in range(p):
                if a or b:
                    D[(a * a + r * b * b) % p, (2 * a * b) % p] = 1
        D2 = np.zeros_like(D)                                                    # D * D in Z[(Z/p)^2], exact
        for s0, s1 in zip(*np.nonzero(D)):
            D2 += np.roll(D, (s0, s1), axis=(0, 1))
        e = np.zeros_like(D)
        e[0, 0] = 1
        G, kappa, x, y = np.ones_like(D), (N - 1) // 4, (p + 1) // 2, (p - 1) // 2
        neg = (-np.arange(p)) % p
        conf = (np.array_equal(D, D[np.ix_(neg, neg)]) and D.sum() == (N - 1) // 2
                and np.array_equal(D2, kappa * e - D + kappa * G))
        M0sq_plus_M1sq = (x * x + y * y) * e + 2 * (x - y) * D + 2 * D2           # M0 = x e + D, M1 = D - y e
        two_M0M1 = 2 * (-x * y * e + (x - y) * D + D2)
        ok = (np.array_equal(M0sq_plus_M1sq, N * e + (N - beta * beta) * G)
              and np.array_equal(two_M0M1, (N - beta * beta) * G) and (x + D.sum()) + (D.sum() - y) == N)
        check(f'p = {p}, n = {2 * N + 1}, beta = {beta}: Paley({N}) is a conference graph (D^2 = {kappa} - D + {kappa} G '
              f'in the group ring, exact), and M0 = {x} I + A, M1 = A - {y} I satisfy M0^2 + M1^2 = {N} I + '
              f'{N - beta * beta} J, 2 M0 M1 = {N - beta * beta} J, column sums {N}: so V^T V = {N} (I + J), a regular '
              f'{2 * N + 1}-simplex in Z^{2 * N + 1} with squared edge {2 * N}', conf and ok)


def main():
    for part in (part_F1, part_F2, part_F3, part_F4, part_F5, part_F6, part_F7, part_F8):
        part()
        print()
    print(f'{"ALL CHECKS PASS" if not FAILS else f"{len(FAILS)} FAILURES"}')
    sys.exit(1 if FAILS else 0)


if __name__ == '__main__':
    main()
