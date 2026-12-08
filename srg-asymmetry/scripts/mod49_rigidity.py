"""MOD7_CODE.md section 3: mod 7 versus mod 49 for two-graphs on 99 points. Exact checks.

Every check can fail. Each line ends in PASS or FAIL; the script exits 1 on any FAIL. All arithmetic is exact
(Python integers, or int64 numpy products whose entries stay below 10^4).

  E1. A two-graph on 99 points with S^2 = 0 (mod 7) but not (mod 49), built from the Paley conference matrix of
      order 50 and the Paley graph on F_49. Its switching class contains a graph with all valencies = 0 (mod 7),
      lambda = 1 and mu = 2 (mod 7) on every pair (a (99,14,1,2)-SRG_7), which is not regular. The spectrum of S
      is +-7 (97 times) and two irrational numbers, so no graph in the switching class is regular. As a
      (0,1,0)-frame over F_7 it has dimension 32 (inside a 99-graph's window) and hyperbolic type (a 99-graph's
      is elliptic).
  E2. The coherence lemma behind Theorem 3.1: for a Seidel matrix E of order n >= 4, 2I + E is positive
      semidefinite only for E switching equivalent to J - I. Exhaustive over all switching classes for
      n = 3..7 (representatives with first row +1), exact PSD test. At n = 3 the triangle is the one exception.
  E3. The general form of Theorem 3.1 at the one size small enough to enumerate (n = 2q + 1 = 7, q = 3): it
      predicts that no Seidel matrix of order 7 has S^2 = 0 (mod 3). Exhaustive.
  E4. The parallel at the prime 3: the bordered Seidel matrix of Paley(9) (order 10) has B^2 = 9I; for order
      10, B^2 = 0 (mod 9) forces B^2 = 9I.
  E5. Arithmetic: the sizes 2p^2 + 1 at which S^2 = p^2 (I + J) has integral solutions need 2(p^2 + 1) to be a
      square; the list starts 1, 7, 41, 239. The case p = 41 is srg(3363, 492, 71, 72), which passes the standard
      feasibility conditions. Also the arithmetic of the non-7-adic pinning congruence for 6273 (Remark 3.8).
  E6. Robustness of E1: every choice in the construction (the 70 nets of AG(2,7) with 4 parallel classes in the
      role of Paley(49), a second block, the direction and number of lines in T, the sign at infinity) that
      gives S^2 = 0 (mod 7) gives frame dimension 32 and hyperbolic type: 2240 matrices.

Usage: python3 -I mod49_rigidity.py        (about 10 seconds; writes nothing, prints the report)
"""
import itertools
import sys
from collections import Counter
from fractions import Fraction

import numpy as np

FAILS = []


def check(label, ok, detail=''):
    print(f'  [{"PASS" if ok else "FAIL"}] {label}' + (f'  ({detail})' if detail else ''))
    if not ok:
        FAILS.append(label)


# ---------------------------------------------------------------- finite fields F_{p^2} = F_p[i], i^2 = -1

def gf_p2(p):
    """Elements (a, b) = a + b i of F_{p^2} for p = 3 (mod 4), indexed a + p b; returns (add, sub, mul, squares)."""
    assert p % 4 == 3
    n = p * p
    elems = [(a, b) for b in range(p) for a in range(p)]

    def idx(e):
        return e[0] % p + p * (e[1] % p)

    def sub(x, y):
        return idx((elems[x][0] - elems[y][0], elems[x][1] - elems[y][1]))

    def mul(x, y):
        a, b = elems[x]
        c, d = elems[y]
        return idx((a * c - b * d, a * d + b * c))

    squares = {mul(x, x) for x in range(1, n)}
    return elems, idx, sub, mul, squares


def paley_seidel(p):
    """Seidel matrix (0 diagonal, -1 on edges, +1 on non-edges) of the Paley graph on F_{p^2}."""
    elems, idx, sub, mul, squares = gf_p2(p)
    n = p * p
    Q = np.ones((n, n), dtype=np.int64)
    for x in range(n):
        for y in range(n):
            if x == y:
                Q[x, y] = 0
            elif sub(x, y) in squares:
                Q[x, y] = -1
    return Q, elems, squares


def is_seidel(S):
    n = S.shape[0]
    off = S[~np.eye(n, dtype=bool)]
    return bool((S == S.T).all() and (np.diag(S) == 0).all() and np.isin(off, (-1, 1)).all())


def frame_dim_type(S, p=7):
    """For a symmetric integer S with S^2 = 0 (mod p): the dimension (rank mod p) of the frame space and its type.
    A basic submatrix S[J, J] (J = pivot columns) is nonsingular; a 2t-dimensional space is hyperbolic exactly
    when (-1)^t det is a square mod p (GIJM Prop. 2.6; CODE99.md Theorem 3.2)."""
    A = [[int(x) % p for x in row] for row in S.tolist()]
    R, J = [], []
    for i, v in enumerate(A):
        w = v[:]
        for pc, r in R:
            if w[pc]:
                f = w[pc]
                w = [(x - f * y) % p for x, y in zip(w, r)]
        nz = next((k for k, x in enumerate(w) if x), None)
        if nz is not None:
            inv = pow(w[nz], p - 2, p)
            w = [x * inv % p for x in w]
            R = [(pc, [(x - r[nz] * y) % p for x, y in zip(r, w)]) for pc, r in R]
            R.append((nz, w))
            J.append(i)
    d = det_mod(S[np.ix_(J, J)], p)
    h = (-1) ** (len(J) // 2) * d % p
    return len(J), d, ('hyperbolic' if pow(h, (p - 1) // 2, p) == 1 else 'elliptic')


def det_mod(M, p):
    """Determinant of an integer matrix modulo a prime p (Gaussian elimination over F_p)."""
    A = [[int(x) % p for x in row] for row in M]
    n, det = len(A), 1
    for c in range(n):
        piv = next((r for r in range(c, n) if A[r][c]), None)
        if piv is None:
            return 0
        if piv != c:
            A[c], A[piv] = A[piv], A[c]
            det = -det
        det = det * A[c][c] % p
        inv = pow(A[c][c], p - 2, p)
        for r in range(c + 1, n):
            if A[r][c]:
                f = A[r][c] * inv % p
                A[r] = [(x - f * y) % p for x, y in zip(A[r], A[c])]
    return det % p


# ---------------------------------------------------------------- E1

def part_E1():
    print('E1. A mod-7 two-graph on 99 points that is not a member')
    Q, elems, squares = paley_seidel(7)
    n49 = 49
    j49 = np.ones(n49, dtype=np.int64)
    check('Paley(49): Q symmetric Seidel matrix, Q j = 0, Q^2 = 49 I - J',
          is_seidel(Q) and not (Q @ j49).any()
          and (Q @ Q == 49 * np.eye(n49, dtype=np.int64) - np.ones((n49, n49), dtype=np.int64)).all(),
          f'{len(squares)} nonzero squares in F_49')
    # conference matrix of order 50 (index 0 = infinity)
    S1 = np.zeros((50, 50), dtype=np.int64)
    S1[0, 1:] = 1
    S1[1:, 0] = 1
    S1[1:, 1:] = Q
    check('conference matrix S1 of order 50: S1^2 = 49 I', (S1 @ S1 == 49 * np.eye(50, dtype=np.int64)).all())
    # three parallel lines in a square direction: direction 1 (a square), lines b = 0, 1, 2
    T = [x for x in range(n49) if elems[x][1] in (0, 1, 2)]
    inT = np.zeros(n49, dtype=bool)
    inT[T] = True
    A49 = (Q == -1).astype(np.int64)
    hits = A49 @ inT.astype(np.int64)
    check('T = three parallel lines of a square direction (21 points): 9 neighbours in T off T, 12 on T',
          len(T) == 21 and set(hits[~inT]) == {9} and set(hits[inT]) == {12},
          f'off T {sorted(set(hits[~inT].tolist()))}, on T {sorted(set(hits[inT].tolist()))}')
    xprime = np.where(inT, -1, 1).astype(np.int64)
    a = np.concatenate(([-1], xprime))
    S1a = S1 @ a
    check('a = (-1, 1 - 2*1_T) is a +-1 eigenvector of S1 for -7: S1 a = -7 a (so S1 a = 0 mod 7)',
          (S1a == -7 * a).all())
    # the 99 x 99 Seidel matrix
    S = np.zeros((99, 99), dtype=np.int64)
    S[:50, :50] = S1
    S[:50, 50:] = np.outer(a, j49)
    S[50:, :50] = np.outer(j49, a)
    S[50:, 50:] = Q
    S2 = S @ S
    check('S is a Seidel matrix of order 99', is_seidel(S))
    check('S^2 = 0 (mod 7): every entry', not (S2 % 7).any())
    bad = np.argwhere(S2 % 49 != 0)
    cross = all((u < 50) != (w < 50) for u, w in bad)
    check('S^2 != 0 (mod 49): the failures are exactly the 2 * 50 * 49 cross pairs, with entries +-7',
          len(bad) == 2 * 50 * 49 and cross and set(np.abs(S2[S2 % 49 != 0]).tolist()) == {7},
          f'{len(bad)} entries')
    off = S2[~np.eye(99, dtype=bool)]
    vals = Counter(off.tolist())
    # triples of the two-graph through a pair u, w: x with S_uw S_ux S_xw = -1; count = (97 - S_uw (S^2)_uw) / 2
    tri = (97 - (S * S2)[~np.eye(99, dtype=bool)]) // 2
    tric = Counter(tri.tolist())
    check('two-graph form: every pair lies in a number of triples = 3 (mod 7)',
          all(t % 7 == 3 for t in tric), f'pairs (ordered) per number of triples {dict(sorted(tric.items()))}')
    print(f'     off-diagonal values of S^2: {dict(sorted(vals.items()))}')
    # switching to valencies = 0 (mod 7)
    x = np.concatenate((a, -xprime))
    check('x = (a, -(1 - 2*1_T)) is a +-1 vector with S x = 0 (mod 7)', not ((S @ x) % 7).any())
    D = np.diag(x)
    Sp = D @ S @ D
    A = (np.ones((99, 99), dtype=np.int64) - np.eye(99, dtype=np.int64) - Sp) // 2
    deg = A.sum(axis=1)
    degc = Counter(deg.tolist())
    check('the switched graph has valencies 28 (21 vertices), 56 (50), 77 (28): all = 0 (mod 7), not regular',
          degc == Counter({56: 50, 77: 28, 28: 21}), f'{dict(sorted(degc.items()))}')
    A2 = A @ A
    adj = A == 1
    non = (A == 0) & ~np.eye(99, dtype=bool)
    check('every adjacent pair has = 1 and every non-adjacent pair = 2 (mod 7) common neighbours: a (99,14,1,2)-SRG_7',
          set((A2[adj] % 7).tolist()) == {1} and set((A2[non] % 7).tolist()) == {2},
          f'lambda values {sorted(set(A2[adj].tolist()))}, mu values {sorted(set(A2[non].tolist()))}')
    check('switching invariance: the switched Seidel matrix still has S^2 = 0 (mod 7) and != 0 (mod 49)',
          not ((Sp @ Sp) % 7).any() and ((Sp @ Sp) % 49).any())
    big = 1_000_003
    d70 = det_mod(S - 70 * np.eye(99, dtype=np.int64), big)
    dm70 = det_mod(S + 70 * np.eye(99, dtype=np.int64), big)
    check('det(S - 70 I) and det(S + 70 I) are nonzero (mod 1000003): no graph in the class is 14- or 84-regular',
          d70 != 0 and dm70 != 0, f'{d70}, {dm70}')
    # the whole spectrum: S maps U = span{(a,0), (0,j)} into itself by [[-7, 49], [50, 0]], and
    # S^2 - 49 I = X Y^T with X = [(a,0), (0,j)], so S^2 = 49 I on the 97-dimensional complement of U
    u1 = np.concatenate((a, np.zeros(49, dtype=np.int64)))
    u2 = np.concatenate((np.zeros(50, dtype=np.int64), j49))
    X = np.stack((u1, u2), axis=1)
    Y = np.stack((np.concatenate((49 * a, -7 * j49)), np.concatenate((-7 * a, 49 * j49))), axis=1)
    disc = 7 * 7 + 4 * 49 * 50
    check('spectrum: S u1 = -7 u1 + 50 u2, S u2 = 49 u1, and S^2 - 49 I = X Y^T exactly; so S has eigenvalues +-7 '
          '(97 of them) and the two roots of x^2 + 7x - 2450, which are irrational',
          (S @ u1 == -7 * u1 + 50 * u2).all() and (S @ u2 == 49 * u1).all()
          and (S2 - 49 * np.eye(99, dtype=np.int64) == X @ Y.T).all() and int(round(disc ** 0.5)) ** 2 != disc,
          f'discriminant {disc} is not a square')
    print('     a k-regular graph in the class would need the even integer 98 - 2k as an eigenvalue of S, with a +-1')
    print('     eigenvector; the only integer eigenvalues are +-7, so no graph in the switching class is regular')
    dim, det7, typ = frame_dim_type(S)
    check('as a (0,1,0)-frame over F_7 it has dimension 32, even and inside the window 26..44 of a 99-graph '
          '(CODE99 Theorems 3.1, 7.4), so the GIJM condition at p = 7 (dimension <= 44) is met',
          dim == 32, f'dimension {dim}')
    check('its frame space is hyperbolic, whereas a 99-graph\'s is elliptic (CODE99 Theorem 3.2): the type tells it apart',
          typ == 'hyperbolic', f'basic determinant {det7} mod 7, {typ}')


# ---------------------------------------------------------------- E2

def is_psd_int(M):
    """Exact positive-semidefiniteness test for a symmetric integer matrix (scaled Schur complements)."""
    n = len(M)
    if n == 0:
        return True
    i = next((k for k in range(n) if M[k][k] > 0), None)
    if i is None:
        return all(M[a][b] == 0 for a in range(n) for b in range(n))
    p = M[i][i]
    rest = [k for k in range(n) if k != i]
    return is_psd_int([[p * M[a][b] - M[a][i] * M[i][b] for b in rest] for a in rest])


def seidel_reps(n):
    """All Seidel matrices of order n with first row and column +1 (one per switching class and more)."""
    pairs = list(itertools.combinations(range(1, n), 2))
    for signs in itertools.product((1, -1), repeat=len(pairs)):
        E = [[0] * n for _ in range(n)]
        for k in range(1, n):
            E[0][k] = E[k][0] = 1
        for (u, w), s in zip(pairs, signs):
            E[u][w] = E[w][u] = s
        yield E


def part_E2():
    print('E2. Coherence lemma: 2I + E positive semidefinite forces E ~ J - I (n >= 4)')
    for n in range(3, 8):
        psd = []
        total = 0
        for E in seidel_reps(n):
            total += 1
            G = [[2 * (u == w) + E[u][w] for w in range(n)] for u in range(n)]
            if is_psd_int(G):
                psd.append(E)
        allplus = [E for E in psd if all(E[u][w] == 1 for u in range(n) for w in range(n) if u != w)]
        if n == 3:
            check(f'n = 3: both representatives are PSD (J - I and the triangle)', len(psd) == 2 and len(allplus) == 1,
                  f'{len(psd)} of {total}')
        else:
            check(f'n = {n}: only E = J - I gives a PSD 2I + E', len(psd) == 1 and len(allplus) == 1,
                  f'{len(psd)} of {total} representatives')
    # the mechanism, on the triangle: an incoherent triple gives c_x = c_u + c_w
    G = np.array([[2, -1, 1], [-1, 2, 1], [1, 1, 2]])
    v = np.array([-1, -1, 1])
    check('incoherent triple: |c_x - c_u - c_w|^2 = 0 exactly (so a fourth vector would meet c_x in 0 or +-2)',
          int(v @ G @ v) == 0)


# ---------------------------------------------------------------- E3

def part_E3():
    print('E3. General form at n = 7, q = 3: no Seidel matrix of order 7 has S^2 = 0 (mod 3)')
    n = 7
    pairs = list(itertools.combinations(range(1, n), 2))
    signs = np.array(list(itertools.product((1, -1), repeat=len(pairs))), dtype=np.int64)
    N = signs.shape[0]
    S = np.zeros((N, n, n), dtype=np.int64)
    S[:, 0, 1:] = 1
    S[:, 1:, 0] = 1
    for k, (u, w) in enumerate(pairs):
        S[:, u, w] = signs[:, k]
        S[:, w, u] = signs[:, k]
    S2 = S @ S
    zero3 = ~(S2 % 3).reshape(N, -1).any(axis=1)
    offv = Counter(np.abs(S2[:, ~np.eye(n, dtype=bool)]).ravel().tolist())
    check('none of the 32768 representatives has S^2 = 0 (mod 3) (S^2 = 0 mod 3 is switching invariant)',
          int(zero3.sum()) == 0, f'{int(zero3.sum())} found; |off-diagonal| values seen {dict(sorted(offv.items()))}')
    Q9, _, _ = paley_seidel(3)
    B = np.zeros((1, 10, 10), dtype=np.int64)
    B[0, 0, 1:] = 1
    B[0, 1:, 0] = 1
    B[0, 1:, 1:] = Q9
    B2 = B @ B
    check('positive control for the same detector: the bordered Paley(9) (order 10) has S^2 = 0 (mod 3)',
          not (B2 % 3).reshape(1, -1).any())


# ---------------------------------------------------------------- E4

def part_E4():
    print('E4. The parallel at 3: the bordered Paley(9)')
    Q9, elems, squares = paley_seidel(3)
    B = np.zeros((10, 10), dtype=np.int64)
    B[0, 1:] = 1
    B[1:, 0] = 1
    B[1:, 1:] = Q9
    check('Paley(9) is srg(9,4,1,2)', set((Q9 == -1).sum(axis=1).tolist()) == {4})
    check('bordered B (order 10): B^2 = 9 I, hence B^2 = 0 (mod 9)', (B @ B == 9 * np.eye(10, dtype=np.int64)).all())
    print('     (order 10: off-diagonal entries of B^2 are sums of 8 terms +-1, even and at most 8 in absolute value,')
    print('      so B^2 = 0 (mod 9) forces B^2 = 9 I: a conference two-graph, whose descendants are srg(9,4,1,2))')


# ---------------------------------------------------------------- E5

def part_E5():
    print('E5. Sizes n = 2p^2 + 1 at which S^2 = p^2 (I + J) can have integral solutions')
    hits = []
    for p in range(1, 100000, 2):
        t = 2 * (p * p + 1)
        r = int(round(t ** 0.5))
        while r * r > t:
            r -= 1
        while (r + 1) ** 2 <= t:
            r += 1
        if r * r == t:
            hits.append(p)
    check('2(p^2 + 1) is a square for p = 1, 7, 41, 239, 1393, 8119, 47321 (p < 10^5) and no other odd p',
          hits == [1, 7, 41, 239, 1393, 8119, 47321], f'{hits}')
    print('     p = 7 gives n = 99 (the 99-graph); p = 41 gives n = 3363 (srg(3363, 492, 71, 72) or its complement)')
    # p = 41: S^2 = 1681 (I + J) gives row sum sigma with sigma^2 = 2 q (q + 1), valency (n - 1 - sigma) / 2,
    # Seidel eigenvalues +-41 on j-perp, adjacency eigenvalues r = 20, s = -21
    q, n = 41 ** 2, 2 * 41 ** 2 + 1
    sig = 41 * 58
    k = (n - 1 - sig) // 2
    r, s = 20, -21
    mu = k + r * s
    lam = mu + r + s
    f = Fraction(-k * (s + 1) * (k - s), (k + r * s) * (r - s))
    g = Fraction(k * (r + 1) * (k - r), (k + r * s) * (r - s))
    krein = ((r + 1) * (k + r + 2 * r * s) <= (k + r) * (s + 1) ** 2
             and (s + 1) * (k + s + 2 * r * s) <= (k + s) * (r + 1) ** 2)
    absb = n <= f * (f + 3) / 2 and n <= g * (g + 3) / 2
    check('p = 41: sigma^2 = 2q(q + 1) with sigma = 2378, giving srg(3363, 492, 71, 72); multiplicities integral, '
          'Krein conditions and absolute bound hold',
          sig * sig == 2 * q * (q + 1) and (k, lam, mu) == (492, 71, 72) and k * (k - lam - 1) == (n - k - 1) * mu
          and f.denominator == 1 and g.denominator == 1 and f + g == n - 1 and krein and absb,
          f'multiplicities {f}, {g}')
    # Remark 3.8: a pinning congruence for 6273 that is not 7-adic
    check('6273: S^2 = 441 I + 5831 J for a member; 3 * 5831 > 6271, so S^2 = 441 I (mod 5831) pins every entry to '
          '+-5831; 6048^2 = 441 + 5831 * 6273; 5831 = 7^3 * 17',
          (56 * 56 * 2 - 8 * 56 + 7) == 5831 and 21 ** 2 == 441 and 3 * 5831 > 6271
          and 6048 ** 2 == 441 + 5831 * 6273 and 5831 == 7 ** 3 * 17 and 6272 < 2 * 5831)


# ---------------------------------------------------------------- E6

def frame_dim_type_np(S, p=7):
    """Vectorised version of frame_dim_type: the same greedy choice of basis rows (in index order), with the basis
    kept in reduced row echelon form, so each row is reduced by one product. Cross-checked against it in E6."""
    A = (S % p).astype(np.int64)
    n = A.shape[0]
    B = np.zeros((0, n), dtype=np.int64)
    piv, J = [], []
    for i in range(n):
        w = A[i].copy()
        if piv:
            w = (w - w[piv] @ B) % p
        nz = np.nonzero(w)[0]
        if nz.size == 0:
            continue
        c = int(nz[0])
        w = w * pow(int(w[c]), p - 2, p) % p
        if piv:
            B = (B - np.outer(B[:, c], w)) % p
        B = np.vstack((B, w))
        piv.append(c)
        J.append(i)
    d = det_mod(S[np.ix_(J, J)], p)
    h = (-1) ** (len(J) // 2) * d % p
    return len(J), d, ('hyperbolic' if pow(h, (p - 1) // 2, p) == 1 else 'elliptic')


def part_E6():
    print('E6. Robustness: the same construction over all its choices (nets, second block, T, sign at infinity)')
    pts = [(x, y) for x in range(7) for y in range(7)]

    def slope(dx, dy):
        return 7 if dx % 7 == 0 else dy * pow(dx, 5, 7) % 7      # 0..6, or 7 for vertical

    dirmat = np.array([[slope(b[0] - a[0], b[1] - a[1]) if a != b else -1 for b in pts] for a in pts])

    def net_seidel(D):
        Q = np.where(np.isin(dirmat, list(D)), -1, 1).astype(np.int64)
        np.fill_diagonal(Q, 0)
        return Q

    def parallel_lines(delta):
        cls = {}
        for i, (x, y) in enumerate(pts):
            cls.setdefault(x if delta == 7 else (y - delta * x) % 7, []).append(i)
        return [cls[k] for k in sorted(cls)]

    j49 = np.ones(49, dtype=np.int64)
    allD = list(itertools.combinations(range(8), 4))
    nets_ok = True
    found = Counter()
    s2_ok = True
    first = None
    for D in allD:
        Q1 = net_seidel(D)
        nets_ok &= bool(not (Q1 @ j49).any() and (Q1 @ Q1 == 49 * np.eye(49, dtype=np.int64) - 1).all())
        S1 = np.zeros((50, 50), dtype=np.int64)
        S1[0, 1:] = 1
        S1[1:, 0] = 1
        S1[1:, 1:] = Q1
        for D2 in (D, allD[(allD.index(D) + 17) % 70]):
            Q2 = net_seidel(D2)
            for delta in range(8):
                ls = parallel_lines(delta)
                for k in (3, 4):
                    T = set().union(*ls[:k])
                    xp = np.array([-1 if x in T else 1 for x in range(49)], dtype=np.int64)
                    for a0 in (1, -1):
                        a = np.concatenate(([a0], xp))
                        if ((S1 @ a) % 7).any():
                            continue
                        S = np.zeros((99, 99), dtype=np.int64)
                        S[:50, :50] = S1
                        S[:50, 50:] = np.outer(a, j49)
                        S[50:, :50] = np.outer(j49, a)
                        S[50:, 50:] = Q2
                        S2 = S @ S
                        s2_ok &= bool(not (S2 % 7).any() and (S2 % 49).any())
                        dim, _, typ = frame_dim_type_np(S)
                        found[(dim, typ)] += 1
                        if first is None:
                            first = S
    check('every 4 of the 8 directions of AG(2,7) give a net Seidel matrix Q with Q j = 0 and Q^2 = 49 I - J', nets_ok,
          '70 nets')
    check('fast frame routine agrees with the exact one on a sample', frame_dim_type_np(first) == frame_dim_type(first))
    check('2240 choices give S^2 = 0 (mod 7) and != 0 (mod 49); all have frame dimension 32 and hyperbolic type',
          s2_ok and found == Counter({(32, 'hyperbolic'): 2240}), f'{dict(found)}')


def main():
    print('Mod 7 versus mod 49 for two-graphs on 99 points: exact checks\n')
    part_E1()
    print()
    part_E2()
    print()
    part_E3()
    print()
    part_E4()
    print()
    part_E5()
    print()
    part_E6()
    print()
    if FAILS:
        print(f'SUMMARY: {len(FAILS)} FAIL')
        for f in FAILS:
            print('  FAIL:', f)
        sys.exit(1)
    print('SUMMARY: all checks PASS')


if __name__ == '__main__':
    main()
