"""WHY_SYMMETRIC.md: exact checks for why the constructions of FREY_SEARCH.md come out symmetric.

Every check can fail. Each line ends in PASS or FAIL; the script exits 1 on any FAIL. Lines marked INFO are
observations printed for the record. All arithmetic is exact (Python integers; numpy int64 with entries below
10^6).

  W1. Collapse. Aut(Paley(49)) acting on the 99 coordinates {0} + F_49 x {1, 2} has 17 orbits on the entries of V
      and 12 orbits on the equations of V^T V = 49 (I + J), against 9801 and 4950.
  W2. Symmetry begets symmetry. The 1 + q + q ansatz (q = p^2, blocks in the Bose-Mesner algebra of Paley(q)),
      classified through its characters: on each nontrivial character the 2 x 2 block X satisfies X^T X = q I.
      For p = 7 and p = 41 there are exactly 32 solutions, every one verified by exact algebra arithmetic, and
      every one has the signed twin swaps as symmetries (2^q symmetries nobody imposed). At p = 7 the list equals
      the exhaustive search of frey_objects.py F6. At p = 41 the character equations allow non-monomial blocks
      (41^2 = 9^2 + 40^2), but integrality forces X(chi_1) = X(chi_2) for them, which puts every block in
      span{I, J}, and none of these meets the trivial-character equations. At p = 3, 5, 11 the averaged equations
      have no solution.
  W3. The bulk is asymmetric. Integral reflections s_r (|r|^2 in {7, 14}, V^T r = 0 mod 7) give new integer
      simplices. Two families are valid for Theorem 4.3: (0, u, -u) with |u|^2 = 7, and a pair of parallel lines
      of AG(2, 7) with opposite signs in one block (proof: columns of V are polynomials of degree <= 6 mod 7 on each
      block, the line pair is a polynomial of degree 5). Nine line-pair reflections give an integer simplex that
      is certified to have no symmetry at all. Ten seeded random walks: each ends either certified asymmetric or
      with an explicit symmetry of order 2, which is exhibited, with the moves that do not respect it.
  W4. Ingredients of Proposition 5.1 (an integral reflection never takes a graph simplex to a graph simplex): row
      spaces, the hub t = V1/10 transforms by the same reflection, and a reflection in a vector of norm 7 or 14 is
      never a signed permutation.

Usage: python3 -I why_symmetric.py        (about 8 s; writes nothing, prints the report)
"""
import importlib.util
import math
import os
import random
import sys
from collections import Counter
from fractions import Fraction

import numpy as np

_spec = importlib.util.spec_from_file_location(
    'frey_objects', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'frey_objects.py'))
F = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(F)
check, info, rank_mod = F.check, F.info, F.rank_mod

T99 = 49 * (np.eye(99, dtype=np.int64) + 1)


def paley49():
    Q, elems = F.paley49_seidel()
    I49, J49 = np.eye(49, dtype=np.int64), np.ones((49, 49), dtype=np.int64)
    return (J49 - I49 - Q) // 2, elems


# ---------------------------------------------------------------- W1

def part_W1(A, elems):
    print('W1. Collapse: orbits of Aut(Paley(49)) on unknowns and on equations')

    def f49(e):
        return e[0] % 7 + 7 * (e[1] % 7)

    def fmul(x, y):
        (a, b), (c, d) = elems[x], elems[y]
        return f49((a * c - b * d, a * d + b * c))

    def fadd(x, y):
        return f49((elems[x][0] + elems[y][0], elems[x][1] + elems[y][1]))

    w = next(x for x in range(1, 49) if len({F_pow(fmul, x, k) for k in range(1, 49)}) == 48)
    gens49 = [[fadd(x, f49((1, 0))) for x in range(49)], [fadd(x, f49((0, 1))) for x in range(49)],
              [fmul(x, fmul(w, w)) for x in range(49)], [f49((elems[x][0], -elems[x][1])) for x in range(49)]]
    # the action on the 99 coordinates: 0 fixed, (1, x) = 1 + x, (2, x) = 50 + x
    gens = [[0] + [1 + s[x] for x in range(49)] + [50 + s[x] for x in range(49)] for s in gens49]
    ok_aut = all(A[s[x], s[y]] == A[x, y] for s in gens49 for x in range(49) for y in range(49))

    def orbits(points, act):
        parent = {x: x for x in points}

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        for g in gens:
            for x in points:
                a, b = find(x), find(act(g, x))
                if a != b:
                    parent[a] = b
        return len({find(x) for x in points})

    ordered = [(i, j) for i in range(99) for j in range(99)]
    unordered = [(i, j) for i in range(99) for j in range(i, 99)]
    n_entries = orbits(ordered, lambda g, e: (g[e[0]], g[e[1]]))
    n_eq = orbits(unordered, lambda g, e: tuple(sorted((g[e[0]], g[e[1]]))))
    check('the four generators (translations by 1 and i, multiplication by a square, Frobenius) are automorphisms of '
          'Paley(49)', ok_aut)
    check('V invariant under Aut(Paley(49)) (acting on both halves, fixing coordinate 0) has 17 free entries instead '
          'of 99^2 = 9801, and V^T V = 49 (I + J) becomes 12 equations instead of 99*100/2 = 4950',
          n_entries == 17 and n_eq == 12, f'{n_entries} entry orbits, {n_eq} equation orbits')
    info('real dimension of the solution set: 4851 = dim O(99) without symmetry; with it, 3 (the averaged 3 x 3 '
         'problem, an O(3)-torsor) + 1 + 1 (one O(2) for each nontrivial character) = 5 = 17 - 12')


def F_pow(fmul, x, k):
    y = x
    for _ in range(k - 1):
        y = fmul(y, x)
    return y


# ---------------------------------------------------------------- W2: characters of the 1 + q + q ansatz

def two_by_two(q):
    """All integer 2 x 2 matrices X (as ((X11, X12), (X21, X22))) with X^T X = q I."""
    r = math.isqrt(q)
    reps = [(a, b) for a in range(-r, r + 1) for b in range(-r, r + 1) if a * a + b * b == q]
    return [((a, -e * b), (b, e * a)) for (a, b) in reps for e in (1, -1)]


def monomial(X):
    return (X[0][1] == 0 and X[1][0] == 0) or (X[0][0] == 0 and X[1][1] == 0)


def trivial(q):
    """Integer (al, be, ga, de, ep, c11, c12, c21, c22) solving the averaged equations R^T G R = q T3, where
    R = [[al, q be, q ga], [de, c11, c12], [ep, c21, c22]] is V on span(e0, 1_1, 1_2), G = diag(1, q, q)."""
    corners = [(al, de, ep) for al in range(-2 * q, 2 * q + 1) if al * al <= 2 * q
               for de in (-1, 0, 1) for ep in (-1, 0, 1) if al * al + q * (de * de + ep * ep) == 2 * q]
    cols = []
    for be in range(-math.isqrt(1 + q), math.isqrt(1 + q) + 1):
        N = q * (1 + q - be * be)
        for c1 in range(-math.isqrt(N), math.isqrt(N) + 1):
            c2 = math.isqrt(N - c1 * c1)
            if c2 * c2 == N - c1 * c1:
                cols += [(be, c1, s) for s in ((c2, -c2) if c2 else (0,))]
    sols = []
    for (al, de, ep) in corners:
        L = [c for c in cols if al * c[0] + de * c[1] + ep * c[2] == q]
        sols += [(al, be, ga, de, ep, c11, c12, c21, c22) for (be, c11, c21) in L for (ga, c12, c22) in L
                 if q * be * ga + c11 * c12 + c21 * c22 == q * q]
    return sols


def to_alg(q, p, c, e1, e2):
    """(x0, x1, x2) with X = x0 I + x1 A + x2 B having eigenvalue c on 1, e1 on E_1, e2 on E_2; None if not integral.
    A = Paley(q) has eigenvalues (q - 1)/2, (p - 1)/2, -(p + 1)/2; B = J - I - A exchanges the last two."""
    k = (q - 1) // 2
    if (2 * c - e1 - e2) % q or (e1 - e2) % p:
        return None
    s, d = (2 * c - e1 - e2) // q, (e1 - e2) // p
    if (s - d) % 2:
        return None
    return (c - k * s, (s + d) // 2, (s - d) // 2)


def alg_mul(q, x, y):
    """Product in span{I, A, B} for a conference graph on q points (k' = (q - 1)/4):
    A^2 = 2k' I + (k' - 1) A + k' B, AB = k' A + k' B, B^2 = 2k' I + k' A + (k' - 1) B."""
    kk = (q - 1) // 4
    return (x[0] * y[0] + 2 * kk * (x[1] * y[1] + x[2] * y[2]),
            x[0] * y[1] + x[1] * y[0] + (kk - 1) * x[1] * y[1] + kk * (x[1] * y[2] + x[2] * y[1]) + kk * x[2] * y[2],
            x[0] * y[2] + x[2] * y[0] + kk * x[1] * y[1] + kk * (x[1] * y[2] + x[2] * y[1]) + (kk - 1) * x[2] * y[2])


def verify(q, s):
    """Exact V^T V = q (I + J), block by block in the algebra (q I + q J = 2q I + q A + q B, q J = q (I + A + B))."""
    al, be, ga, de, ep, X = s
    k = (q - 1) // 2
    cs = lambda x: x[0] + k * (x[1] + x[2])
    bord = (be, ga)
    if al * al + q * (de * de + ep * ep) != 2 * q:
        return False
    if any(al * bord[j] + de * cs(X[0][j]) + ep * cs(X[1][j]) != q for j in (0, 1)):
        return False
    for i in (0, 1):
        for j in (0, 1):
            g = tuple(bord[i] * bord[j] + u + v for u, v in zip(alg_mul(q, X[0][i], X[0][j]),
                                                                alg_mul(q, X[1][i], X[1][j])))
            if g != ((2 * q, q, q) if i == j else (q, q, q)):
                return False
    return True


def signed_twin(s, sig):
    """Exchanging the coordinates (1, v), (2, v) (with sign sig on both) together with the vertices (1, v), (2, v)
    maps V to itself, for every v: the four blocks share their A- and B-coefficients up to sig, and so on."""
    al, be, ga, de, ep, ((X11, X12), (X21, X22)) = s
    off = lambda x, t=1: (t * x[1], t * x[2])
    return (be == ga and de == sig * ep and off(X11) == off(X12) == off(X21, sig) == off(X22, sig)
            and X11[0] == sig * X22[0] and X12[0] == sig * X21[0])


def classify(p):
    q = p * p
    O, T = two_by_two(q), trivial(q)
    sols = []
    for X1 in O:
        for X2 in O:
            for (al, be, ga, de, ep, c11, c12, c21, c22) in T:
                c = ((c11, c12), (c21, c22))
                X = [[to_alg(q, p, c[i][j], X1[i][j], X2[i][j]) for j in (0, 1)] for i in (0, 1)]
                if all(x is not None for row in X for x in row):
                    sols.append(((al, be, ga, de, ep, (tuple(X[0]), tuple(X[1]))), X1, X2))
    return O, T, sols


def build99(s, A):
    """The 99 x 99 matrix of an ansatz solution at p = 7."""
    al, be, ga, de, ep, ((X11, X12), (X21, X22)) = s
    I49, J49 = np.eye(49, dtype=np.int64), np.ones((49, 49), dtype=np.int64)
    B = J49 - I49 - A
    blk = lambda x: x[0] * I49 + x[1] * A + x[2] * B
    one = np.ones((49, 1), dtype=np.int64)
    return np.vstack([np.hstack([[[al]], be * one.T, ga * one.T]),
                      np.hstack([de * one, blk(X11), blk(X12)]), np.hstack([ep * one, blk(X21), blk(X22)])])


def f6_solutions():
    """The exhaustive F6 search of frey_objects.py (target 49 (I + J)), as tuples."""
    def mul(x, y):
        return alg_mul(49, x, y)
    add = lambda x, y: tuple(a + b for a, b in zip(x, y))
    cs = lambda x: x[0] + 24 * x[1] + 24 * x[2]
    els = [(a, b, c) for a in range(-10, 11) for b in range(-2, 3) for c in range(-2, 3)
           if a * a + 24 * b * b + 24 * c * c <= 98]
    cols = [(be, X1, X2) for X1 in els for X2 in els for be in range(-10, 11)
            if X1[0] ** 2 + 24 * X1[1] ** 2 + 24 * X1[2] ** 2 + X2[0] ** 2 + 24 * X2[1] ** 2 + 24 * X2[2] ** 2
            + be * be == 98 and add(mul(X1, X1), mul(X2, X2)) == (98 - be * be, 49 - be * be, 49 - be * be)]
    corners = [(al, de, ep) for al in range(-10, 11) for de in (-1, 0, 1) for ep in (-1, 0, 1)
               if al * al + 49 * (de * de + ep * ep) == 98]
    return {(al, be, ga, de, ep, X11, X12, X21, X22)
            for (be, X11, X21) in cols for (ga, X12, X22) in cols
            if add(mul(X11, X12), mul(X21, X22)) == (49 - be * ga,) * 3
            for al, de, ep in corners
            if al * be + de * cs(X11) + ep * cs(X21) == 49 and al * ga + de * cs(X12) + ep * cs(X22) == 49}


def part_W2(A):
    print('W2. Symmetry begets symmetry: the 1 + q + q ansatz through its characters')
    for p in (7, 41):
        q = p * p
        O, T, sols = classify(p)
        nmono = sum(monomial(X) for X in O)
        ok_ver = all(verify(q, s) for s, _, _ in sols)
        ok_mono = all(monomial(X1) and monomial(X2) for _, X1, X2 in sols)
        ok_twin = all(signed_twin(s, 1) or signed_twin(s, -1) for s, _, _ in sols)
        big = sorted({max([abs(v) for v in s[:5]] + [abs(t) for row in s[5] for x in row for t in x])
                      for s, _, _ in sols})
        check(f'p = {p}, n = {2 * q + 1}: the 2 x 2 integer matrices X with X^T X = {q} I number {len(O)}, of which '
              f'{nmono} are {p} times a signed permutation; the ansatz has exactly 32 solutions, each verified exactly '
              f'(V^T V = {q} (I + J) in the algebra)', len(sols) == 32 and ok_ver
              and (len(O), nmono) == ({7: (8, 8), 41: (24, 8)}[p]), f'{len(sols)} solutions, largest entry {big}')
        check(f'p = {p}: in every solution both nontrivial characters are {p} times a signed permutation, and every '
              f'solution has the {q} signed twin swaps as symmetries: at least 2^{q} symmetries beyond the imposed '
              f'group', ok_mono and ok_twin)
        if p == 7:
            mine = {(s[0], s[1], s[2], s[3], s[4], s[5][0][0], s[5][0][1], s[5][1][0], s[5][1][1]) for s, _, _ in sols}
            check('p = 7: the character classification gives exactly the 32 solutions of the exhaustive algebra search '
                  '(F6 of frey_objects.py)', mine == f6_solutions())
            full = []
            for s, _, _ in sols:
                V = build99(s, A)
                sig = 1 if signed_twin(s, 1) else -1
                ok = np.array_equal(V.T @ V, T99)
                for v in range(49):
                    P = list(range(99))
                    P[1 + v], P[50 + v] = 50 + v, 1 + v
                    D = np.ones(99, dtype=np.int64)
                    D[[1 + v, 50 + v]] = sig
                    ok = ok and np.array_equal((D[:, None] * V[P])[:, P], V)
                full.append(ok)
            check('p = 7, on the full 99 x 99 matrices: V^T V = 49 (I + J), and each of the 49 signed twin swaps maps the '
                  'simplex to itself, for all 32 solutions', all(full))
            r2 = [(a, b) for a in range(-7, 8) for b in range(-7, 8) if a * a + b * b == 49]
            check('the reason at p = 7: 49 is a sum of two squares only as 49 + 0 (7 = 3 mod 4), so each column of X(chi) '
                  'is (+-7, 0) or (0, +-7)', sorted(r2) == [(-7, 0), (0, -7), (0, 7), (7, 0)], f'{len(r2)} representations')
        else:
            cong = [(X1, X2) for X1 in O for X2 in O
                    if all((X1[i][j] - X2[i][j]) % p == 0 for i in (0, 1) for j in (0, 1))]
            nm = [(X1, X2) for X1, X2 in cong if not (monomial(X1) and monomial(X2))]
            alive = [(X1, X2, t) for X1, X2 in nm for t in T
                     if all(to_alg(q, p, ((t[5], t[6]), (t[7], t[8]))[i][j], X1[i][j], X2[i][j]) is not None
                            for i in (0, 1) for j in (0, 1))]
            check('p = 41: 41^2 = 9^2 + 40^2 gives 16 non-monomial X; integrality needs X(chi_1) = X(chi_2) mod 41 in '
                  'every entry, which for them means X(chi_1) = X(chi_2), so x1 = x2 in every block (block in span{I, J}, '
                  'symmetric under all of S_1681); none of these meets the averaged equations',
                  len(nm) == 16 and all(X1 == X2 for X1, X2 in nm) and not alive,
                  f'{len(cong)} congruent pairs, {len(nm)} non-monomial, {len(alive)} survive')
    empty = {p: (len(trivial(p * p)), len(classify(p)[2])) for p in (3, 5, 11)}
    check('p = 3, 5, 11 (no integer beta with p^2 + 1 = 2 beta^2): the averaged equations have no integer solution, so '
          'the ansatz is empty, as the Pell condition of Theorem 4.3 suggests', all(v == (0, 0) for v in empty.values()),
          f'{empty}')
    # controls
    s0 = classify(7)[2][0][0]
    al, be, ga, de, ep, ((X11, X12), (X21, X22)) = s0
    bad = (al, be, ga, de, ep, (((X11[0] + 1, X11[1], X11[2]), X12), (X21, X22)))
    nontwin = (al, be, ga, de, ep, ((X11, (X12[0], X12[1] + 1, X12[2])), (X21, X22)))
    check('controls: changing one coefficient breaks V^T V = 49 (I + J) and the twin test; [[9, -40], [40, 9]] is not '
          'monomial; the averaged equations alone have 48 solutions at both primes',
          not verify(49, bad) and not (signed_twin(nontwin, 1) or signed_twin(nontwin, -1))
          and not monomial(((9, -40), (40, 9))) and len(trivial(49)) == 48 == len(trivial(1681)))


# ---------------------------------------------------------------- W3: integral reflections

def reflect(V, r):
    """s_r V for |r|^2 in {7, 14} with V^T r = 0 mod 7, else None."""
    a, n = V.T @ r, int(r @ r)
    if n not in (7, 14) or (a % 7).any():
        return None
    return V - (14 // n) * np.outer(r, a // 7)


def refine(W):
    """Colour refinement on the rows and columns of an integer matrix; colours are canonical (ranks of sorted
    signatures), so isomorphic matrices give identical histories. Returns row colours, column colours, history."""
    n, m = W.shape
    rc, cc, hist = [0] * n, [0] * m, []
    while True:
        rsig = [(rc[i], tuple(sorted(zip(W[i].tolist(), cc)))) for i in range(n)]
        csig = [(cc[j], tuple(sorted(zip(W[:, j].tolist(), rc)))) for j in range(m)]
        ru = {s: k for k, s in enumerate(sorted(set(rsig)))}
        cu = {s: k for k, s in enumerate(sorted(set(csig)))}
        hist.append((tuple(sorted(rsig)), tuple(sorted(csig))))
        nrc, ncc = [ru[s] for s in rsig], [cu[s] for s in csig]
        if len(ru) == len(set(rc)) and len(cu) == len(set(cc)):
            return nrc, ncc, hist
        rc, cc = nrc, ncc


def certify(V):
    """(row classes, column classes, open base points). A symmetry x -> Dx + c fixing the origin permutes rows and
    columns of |V| simultaneously, so a discrete refinement leaves only D = diagonal signs, and DV = V forces D = I.
    A symmetry moving the origin sends some vertex v_k to 0, so the star {v_j - v_k, -v_k} is a signed row and
    column permutation of V; k is excluded when row norms or refinement histories differ."""
    rc, cc, h = refine(np.abs(V))
    norms = sorted((V * V).sum(1).tolist())
    open_k = []
    for k in range(V.shape[1]):
        vk = V[:, k]
        S = np.stack([V[:, j] - vk for j in range(V.shape[1]) if j != k] + [-vk], axis=1)
        if sorted((S * S).sum(1).tolist()) == norms and refine(np.abs(S))[2] == h:
            open_k.append(k)
    return len(set(rc)), len(set(cc)), open_k


def excess(V):
    return int((np.abs(V) * (np.abs(V) - 1)).sum())


def line_pair(elems, c1, c2, direction):
    """+1 on the line {coord = c1}, -1 on {coord = c2}; coord = a, b or a + d b for the element a + b i of F_49."""
    s = np.zeros(49, dtype=np.int64)
    for x, (a, b) in enumerate(elems):
        coord = a if direction == 0 else b if direction == 1 else (a + direction * b) % 7
        s[x] = (coord == c1) - (coord == c2)
    return s


def walk(V0, elems, seed, nmax, stop_when_certified=True):
    rng = random.Random(seed)
    V, kinds, ok, rs = V0, '', True, []
    for _ in range(nmax):
        for _ in range(4000):
            if rng.choice(['line', 'anti']) == 'line':
                d, (c1, c2), blk = rng.randrange(7), rng.sample(range(7), 2), rng.choice([1, 2])
                r = np.zeros(99, dtype=np.int64)
                r[(1 if blk == 1 else 50):(50 if blk == 1 else 99)] = line_pair(elems, c1, c2, d)
                kind = 'l'
            else:
                u = np.zeros(49, dtype=np.int64)
                for x in rng.sample(range(49), 7):
                    u[x] = rng.choice([-1, 1])
                r, kind = np.concatenate([[0], u, -u]), 'a'
            W = reflect(V, r)
            if W is not None and not np.array_equal(W, V):
                break
        else:
            return V, kinds, ok, 'stalled', rs
        ok = ok and np.array_equal(W.T @ W, T99)
        V, kinds = W, kinds + kind
        rs.append(r)
        if stop_when_certified:
            c = certify(V)
            if c[0] == 99 == c[1] and not c[2]:
                return V, kinds, ok, 'certified', rs
    return V, kinds, ok, 'limit', rs


def part_W3(A, elems):
    print('W3. The bulk is asymmetric: integral reflections')
    V0 = F.seven_simplex(A)
    t0 = V0 @ np.ones(99, dtype=np.int64)
    # validity of the two families on Theorem 4.3
    lines = []
    for d in range(7):
        for c1 in range(7):
            for c2 in range(7):
                if c1 != c2:
                    for blk in (1, 2):
                        r = np.zeros(99, dtype=np.int64)
                        r[(1 if blk == 1 else 50):(50 if blk == 1 else 99)] = line_pair(elems, c1, c2, d)
                        lines.append(r)
    ok_lines = all(reflect(V0, r) is not None and np.array_equal(reflect(V0, r).T @ reflect(V0, r), T99)
                   and int(r @ t0) == 0 for r in lines)
    rng = random.Random(0)
    antis = []
    for _ in range(200):
        u = np.zeros(49, dtype=np.int64)
        for x in rng.sample(range(49), 7):
            u[x] = rng.choice([-1, 1])
        antis.append(np.concatenate([[0], u, -u]))
    ok_anti = all(np.array_equal(V0.T @ r, 7 * r) and np.array_equal(reflect(V0, r), V0 - np.outer(r, r))
                  and int(r @ t0) == 0 for r in antis)
    check('all 588 line-pair vectors (7 directions, ordered pairs of parallel lines, 2 blocks) are valid for Theorem '
          '4.3 and give integer simplices; for 200 random u with |u|^2 = 7, r = (0, u, -u) has V^T r = 7r, so '
          's_r V = V - r r^T; both families have r . t = 0 for the hub t = V1/10 = (49, 5, ..., 5)',
          ok_lines and ok_anti)
    # the reason for the line pairs: degree <= 6 columns against a degree-5 vector
    mons6 = [(i, j) for i in range(7) for j in range(7) if i + j <= 6]
    P6 = np.array([[pow(a, i, 7) * pow(b, j, 7) % 7 for (i, j) in mons6] for (a, b) in elems], dtype=np.int64)
    r_poly = rank_mod(P6.T, 7)
    r_both = [rank_mod(np.vstack([P6.T, V0[rows, :].T]), 7) for rows in (slice(1, 50), slice(50, 99))]
    sums = all(sum(pow(a, i, 7) * pow(b, j, 7) for a in range(7) for b in range(7)) % 7 == 0
               for i in range(12) for j in range(12) if i + j <= 11)

    def coord(e, d):
        return e[0] if d == 0 else e[1] if d == 1 else (e[0] + d * e[1]) % 7
    lagrange = all(np.array_equal(line_pair(elems, c1, c2, d) % 7,
                                  np.array([(-(c1 - c2) * math.prod(coord(e, d) - c for c in range(7) if c not in (c1, c2)))
                                            % 7 for e in elems]))
                   for d in range(7) for c1 in range(7) for c2 in range(7) if c1 != c2)
    ell = np.array([1 if a == 0 else 0 for (a, b) in elems], dtype=np.int64)       # one line: degree 6
    check('reason: modulo 7 every column of V, restricted to either block, is a polynomial in (a, b) of degree <= 6 '
          '(in the span of the 28 monomials); every line pair is -(c1 - c2) prod over the other 5 values c of (coord - c), '
          'degree 5; every monomial of degree <= 11 sums to 0 over F_7^2. Control: a single line (degree 6) is not '
          'orthogonal to all columns', r_both == [r_poly, r_poly] and r_poly == 28 and sums and lagrange
          and ((V0[1:50, :].T @ ell) % 7).any(), f'rank {r_poly}, with columns {r_both}')
    # the 9-move path (seed 1) and its certificate
    c_start = certify(V0)
    V9, kinds, ok, how, _ = walk(V0, elems, 1, 40)
    c_end = certify(V9)
    check('control: the start (Theorem 4.3) is not certified: colour refinement leaves 2 row and 2 column classes, and '
          'the base point v_0 is open (the symmetry of Proposition 4.6(b) exchanges it with the origin)',
          c_start == (2, 2, [0]), f'{c_start}')
    check('nine line-pair reflections (seed 1) give an integer simplex V9 with V9^T V9 = 49 (I + J) at every step, '
          'whose refinement is discrete (99 row and 99 column classes) and no base point is open: V9 has no symmetry '
          'except the identity', how == 'certified' and ok and len(kinds) == 9 and c_end == (99, 99, []),
          f'{kinds}, {c_end[0]} / {c_end[1]} classes')
    info(f'V9: largest entry {int(np.abs(V9).max())} (start 5), excess sum |v|(|v| - 1) = {excess(V9)} (start '
         f'{excess(V0)}; 0 exactly for a graph, Theorem 4.4), mod-7 rank {rank_mod(V9, 7)} (start {rank_mod(V0, 7)}; '
         f'a graph needs 26 to 44), hub V1/10 unchanged: {np.array_equal(V9 @ np.ones(99, dtype=np.int64), t0)}')
    # ten walks
    gs = list(range(99))
    gs[1:50], gs[50:] = list(range(50, 99)), list(range(1, 50))
    lines_out, outcome = [], Counter()
    for seed in range(1, 11):
        V, kinds, ok, how, rs = walk(V0, elems, seed, 30)
        hub = np.array_equal(V @ np.ones(99, dtype=np.int64), t0)

        def against(perm):            # moves not respecting the involution perm, and whether each occurs twice
            bad = [i for i, r in enumerate(rs) if not (np.array_equal(r[perm], r) or np.array_equal(r[perm], -r))]
            twice = all(sum(np.array_equal(rs[j], rs[i]) or np.array_equal(rs[j], -rs[i]) for j in range(len(rs))) == 2
                        for i in bad)
            return f'moves not respecting it: {bad}' + (' (one reflection, applied twice)' if bad and twice else '')
        if how == 'certified':
            outcome['certified'] += 1
            lines_out.append(f'seed {seed}: certified asymmetric after {len(kinds)} moves')
            good = ok and hub
        else:
            rc, cc, _ = refine(np.abs(V))
            if np.array_equal(V[gs][:, gs], V):
                outcome['half swap'] += 1
                lines_out.append(f'seed {seed}: {how} after {len(kinds)} moves ({kinds}); the swap of the two halves is '
                                 f'a symmetry; {against(gs)}')
                good = ok and hub
            else:
                dup = [c for c, k in Counter(rc).items() if k == 2]
                ri = [i for i in range(99) if rc[i] in dup]
                P = list(range(99))
                good = ok and hub and len(ri) == 2
                if good:
                    P[ri[0]], P[ri[1]] = ri[1], ri[0]
                    good = np.array_equal(V[P][:, P], V)
                outcome['transposition'] += 1
                lines_out.append(f'seed {seed}: {how} after {len(kinds)} moves; exchanging coordinates {ri} (and the '
                                 f'vertices {ri}) is a symmetry; {against(P) if len(ri) == 2 else ""}')
        if not good:
            outcome['unexplained'] += 1
    for s in lines_out:
        info(s)
    check('ten seeded random walks (line pairs and antisymmetric moves, at most 30 moves): every walk ends either '
          'certified asymmetric or with an explicit symmetry of order 2 that is verified; V^T V = 49 (I + J) and the '
          'hub are kept at every step', outcome['unexplained'] == 0 and sum(outcome.values()) == 10,
          f'{dict(outcome)}')
    info('the antisymmetric moves r = (0, u, -u) commute with the swap of the two halves (it sends r to -r), so walks '
         'made of them keep that symmetry; a symmetry g of V with g r = +-r is a symmetry of s_r V')
    return V0, V9


# ---------------------------------------------------------------- W4: ingredients of Proposition 5.1

def part_W4(V0, V9, elems):
    print('W4. Ingredients of Proposition 5.1 (no graph-to-graph reflection)')
    rng = random.Random(5)
    ok_rows, ok_hub, tried = True, True, 0
    for V in (V0, V9):
        t = V @ np.ones(99, dtype=np.int64)
        for d in range(7):
            for blk in (1, 2):
                c1, c2 = rng.sample(range(7), 2)
                r = np.zeros(99, dtype=np.int64)
                r[(1 if blk == 1 else 50):(50 if blk == 1 else 99)] = line_pair(elems, c1, c2, d)
                W = reflect(V, r)
                if W is None:
                    continue
                tried += 1
                u = (V.T @ r) // 7
                ok_rows = ok_rows and rank_mod(np.vstack([V, u]), 7) == rank_mod(np.vstack([V, u, W]), 7)
                n = int(r @ r)
                tw = W @ np.ones(99, dtype=np.int64)
                ok_hub = ok_hub and np.array_equal(n * tw, n * t - 2 * int(r @ t) * r)
    check('rows of s_r V lie in rowspace(V) + <V^T r / 7> modulo 7, and the hub t = V1 transforms as s_r(t) '
          '(on line-pair reflections of Theorem 4.3 and of V9)', ok_rows and ok_hub and tried > 0, f'{tried} reflections')
    allowed = {n: [x for x in range(0, 4) if x * x <= n and Fraction(n - 2 * x * x, n) in (0, 1, -1)] for n in (7, 14)}
    check('a reflection s_r with |r|^2 = 7 or 14 is never a signed permutation: its diagonal entries 1 - 2 r_i^2/|r|^2 '
          'lie in {0, +-1} only for r_i = 0 (exact fractions)', allowed == {7: [0], 14: [0]}, f'{allowed}')


def main():
    A, elems = paley49()
    part_W1(A, elems)
    print()
    part_W2(A)
    print()
    V0, V9 = part_W3(A, elems)
    print()
    part_W4(V0, V9, elems)
    print()
    if F.FAILS:
        print(f'{len(F.FAILS)} FAIL(S)')
        sys.exit(1)
    print('ALL CHECKS PASS')


if __name__ == '__main__':
    main()
