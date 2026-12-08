"""The 3-phenomenon and the 7-phenomenon, side by side (TWO_PHENOMENA.md).

    python3 -I scripts/two_phenomena.py [DIR_WITH_243_EDGE_FILES]

Parts (each check prints PASS or FAIL; the script exits with status 1 on any FAIL):
  A  one congruence: S^2 = (49/32) J (mod p^2) at every special prime; 7^2 + 2^5 = 3^4; where j sits
  B  the two pinned orders n = p^2 + 1 and n = 2p^2 + 1, and which members sit in them
  C  order 10: S^2 = 0 (mod 3) already forces the conference matrix (exhaustive, with a control), and the
     finite-geometry facts used in the proof; order 50 at p = 7 for Cayley descendants (exhaustive)
  D  the Paley conference matrix as an entrywise power of the Gram matrix of the elliptic quadric; the rank
     bound and where it meets the Witt index; rescaling the quadric to +-1 (with a positive control)
  E  the same construction at 3 and 7: the conference matrix of slot 1, and the slot-2 impostor, which is a
     disjoint union of two smaller graphs with the right local eigenvalues (order 19 at 3, order 99 at 7)
  F  shapes of the defect S^2 - d^2 I; which disjoint unions fit a pinned slot
  G  the frames over F_3 of the known 243-graphs (needs the directory argument; BvLS alone otherwise)
  H  the 3-row as exact dilations (Cayley quotients of BvLS and of the grid); the 7-row: 3-cell quotients of 99

Exact arithmetic throughout (Python integers, numpy int64 far below overflow, linear algebra mod primes).
Runs in about 40 seconds; most of it is the exhaustive searches of Part C. File names are printed as basenames.
"""
import itertools
import math
import os
import sys
from collections import Counter

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mod49_rigidity as M  # noqa: E402  (Paley construction, ranks and types mod p)

FAILS = []


def check(label, ok, detail=''):
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}" + (f'   ({detail})' if detail else ''))
    if not ok:
        FAILS.append(label)


def frame(S, p):
    """(dimension, determinant of a basic submatrix, type) of the space spanned by the frame of S mod p."""
    g, d, t = M.frame_dim_type_np(np.asarray(S, dtype=np.int64), p)
    return g, d, (t if g % 2 == 0 else 'odd dimension')


def rank_rect(X, p):
    """Rank over F_p (p prime) of an integer matrix of any shape, by Gauss-Jordan elimination."""
    A = (np.asarray(X, dtype=np.int64) % p).copy()
    rk = 0
    for c in range(A.shape[1]):
        nz = np.nonzero(A[rk:, c])[0]
        if nz.size == 0:
            continue
        piv = rk + int(nz[0])
        A[[rk, piv]] = A[[piv, rk]]
        A[rk] = A[rk] * pow(int(A[rk, c]), p - 2, p) % p
        f = A[:, c].copy()
        f[rk] = 0
        A = (A - np.outer(f, A[rk])) % p
        rk += 1
        if rk == A.shape[0]:
            break
    return rk


def solve_mod(rows, rhs, p):
    """A solution of rows . c = rhs over F_p, or None."""
    A = [[x % p for x in r] + [b % p] for r, b in zip(rows, rhs)]
    ncol = len(A[0]) - 1
    rk, piv = 0, []
    for c in range(ncol):
        pr = next((r for r in range(rk, len(A)) if A[r][c]), None)
        if pr is None:
            continue
        A[rk], A[pr] = A[pr], A[rk]
        inv = pow(A[rk][c], p - 2, p)
        A[rk] = [x * inv % p for x in A[rk]]
        for r in range(len(A)):
            if r != rk and A[r][c]:
                f = A[r][c]
                A[r] = [(x - f * y) % p for x, y in zip(A[r], A[rk])]
        piv.append(c)
        rk += 1
    if any(not any(r[:-1]) and r[-1] for r in A):
        return None
    sol = [0] * ncol
    for i, c in enumerate(piv):
        sol[c] = A[i][-1]
    return sol


def seidel(A):
    n = A.shape[0]
    return np.ones((n, n), dtype=np.int64) - np.eye(n, dtype=np.int64) - 2 * A


def bordered(S):
    n = S.shape[0]
    B = np.zeros((n + 1, n + 1), dtype=np.int64)
    B[0, 1:] = 1
    B[1:, 0] = 1
    B[1:, 1:] = S
    return B


def is_srg(A, k, lam, mu):
    n = A.shape[0]
    A2 = A @ A
    off = ~np.eye(n, dtype=bool)
    return bool((A.sum(1) == k).all() and (A2[(A == 1) & off] == lam).all() and (A2[(A == 0) & off] == mu).all())


def is_square(n):
    return n >= 0 and math.isqrt(n) ** 2 == n


def params(m):
    d2 = 8 * m - 7
    d = math.isqrt(d2)
    assert d * d == d2, m
    return {'m': m, 'v': 2 * m * m + 1, 'k': 2 * m, 'd': d, 'c': 2 * m * m - 8 * m + 7, 'sigma': 2 * m * (m - 2)}


MEMBERS = [2, 7, 11, 56, 497]


# ------------------------------------------------------------------ graphs used below

def gf3_nullspace(rows, n):
    A = [r[:] for r in rows]
    piv, rk = [], 0
    for c in range(n):
        pr = next((r for r in range(rk, len(A)) if A[r][c] % 3), None)
        if pr is None:
            continue
        A[rk], A[pr] = A[pr], A[rk]
        inv = 1 if A[rk][c] % 3 == 1 else 2
        A[rk] = [x * inv % 3 for x in A[rk]]
        for r in range(len(A)):
            if r != rk and A[r][c] % 3:
                f = A[r][c]
                A[r] = [(x - f * y) % 3 for x, y in zip(A[r], A[rk])]
        piv.append(c)
        rk += 1
    basis = []
    for fc in (c for c in range(n) if c not in piv):
        v = [0] * n
        v[fc] = 1
        for i, c in enumerate(piv):
            v[c] = (-A[i][fc]) % 3
        basis.append(v)
    return basis


def bvls():
    """BvLS = Cay(F_3^5, +-columns of a parity-check matrix of the ternary Golay code); returns A, V, columns."""
    g = [2, 0, 1, 2, 1, 1]
    G = [[0] * i + g + [0] * (5 - i) for i in range(6)]
    H = gf3_nullspace(G, 11)
    cols = [tuple(H[r][c] for r in range(5)) for c in range(11)]
    V = list(itertools.product(range(3), repeat=5))
    ix = {v: i for i, v in enumerate(V)}
    A = np.zeros((243, 243), dtype=np.int64)
    for v in V:
        for h in cols:
            for t in (1, 2):
                A[ix[v], ix[tuple((a + t * b) % 3 for a, b in zip(v, h))]] = 1
    return A, V, cols


def grid9():
    pts = list(itertools.product(range(3), repeat=2))
    A = np.zeros((9, 9), dtype=np.int64)
    for i, (a, b) in enumerate(pts):
        for j, (c, d) in enumerate(pts):
            if ((c - a) % 3, (d - b) % 3) in ((1, 0), (2, 0), (0, 1), (0, 2)):
                A[i, j] = 1
    return A, pts


def load_243(directory):
    out = []
    if not directory or not os.path.isdir(directory):
        return out
    for f in sorted(os.listdir(directory)):
        if not f.endswith('.edges'):
            continue
        A = np.zeros((243, 243), dtype=np.int64)
        for line in open(os.path.join(directory, f)):
            if line.strip():
                u, w = map(int, line.split())
                A[u, w] = A[w, u] = 1
        out.append((os.path.basename(f), A))
    return out


# ------------------------------------------------------------------ A

def part_A(graphs243):
    print('A. One congruence at every special prime')
    inv32 = {9: pow(32, -1, 9), 49: pow(32, -1, 49), 81: pow(32, -1, 81)}
    for m in MEMBERS:
        P = params(m)
        d, c, v = P['d'], P['c'], P['v']
        ok = 32 * c == d ** 4 - 18 * d ** 2 + 49 and 32 * (v - 1) == (d * d + 7) ** 2
        res = []
        for p in (3, 7):
            if d % p == 0:
                q = p * p
                cc, vv = c % q, v % q
                res.append(f'mod {q}: c = {cc}, v = {vv}')
                ok = ok and cc == 49 * inv32[q] % q and vv == (49 * inv32[q] + 1) % q
        check(f'm = {m} (v = {v}, d = {d}): 32c = d^4 - 18d^2 + 49, 32(v - 1) = (d^2 + 7)^2, '
              'and c = 49/32, v = 49/32 + 1 modulo p^2 for each special p', ok, '; '.join(res))
    check('49/32 = 0 (mod 49) and 49/32 = -1 (mod 81), because 7^2 + 2^5 = 3^4',
          49 * inv32[49] % 49 == 0 and 49 * inv32[81] % 81 == 80 and 7 ** 2 + 2 ** 5 == 3 ** 4)
    check('so modulo p^2: S^2 = 0 at p = 7 and S^2 = -J at p = 3; when 9 | d even S^2 = -J (mod 81)',
          all((params(m)['c'] % 49 == 0) for m in (7, 56, 497))
          and all(params(m)['c'] % 9 == 8 for m in (2, 11, 56, 497))
          and all(params(m)['c'] % 81 == 80 for m in (11, 497)))
    A9, _ = grid9()
    S9 = seidel(A9)
    Ab, _, _ = bvls()
    Sb = seidel(Ab)
    J9 = np.ones((9, 9), dtype=np.int64)
    J243 = np.ones((243, 243), dtype=np.int64)
    check('3 x 3 grid: S^2 = -J (mod 9)', not ((S9 @ S9 + J9) % 9).any())
    check('BvLS: S^2 = -J (mod 81)', not ((Sb @ Sb + J243) % 81).any())
    for name, A in graphs243:
        S = seidel(A)
        check(f'{name}: S^2 = -J (mod 81)', not ((S @ S + J243) % 81).any())
    S2 = Sb @ Sb
    check('negative control: BvLS at the non-special prime 7 has S^2 = 81 I + 161 J = 32 I + 14 J (mod 49), not 0',
          not ((S2 - 32 * np.eye(243, dtype=np.int64) - 14 * J243) % 49).any() and bool((S2 % 49).any()))
    # where j sits
    j9 = np.ones((1, 9), dtype=np.int64)
    j243 = np.ones((1, 243), dtype=np.int64)
    ins = [rank_rect(np.vstack([S9, j9]), 3) == rank_rect(S9, 3), rank_rect(np.vstack([Sb, j243]), 3) == rank_rect(Sb, 3)]
    for name, A in graphs243:
        S = seidel(A)
        ins.append(rank_rect(np.vstack([S, j243]), 3) == rank_rect(S, 3))
    check(f'at p = 3 the all-ones vector j lies in the code (row space of S mod 3), for all {len(ins)} graphs tested',
          all(ins))
    check('at p = 7 it cannot: j.j = v = 1 (mod 7) for every open member, while the code is totally isotropic',
          all(params(m)['v'] % 7 == 1 for m in (7, 56, 497)))


# ------------------------------------------------------------------ B

def abs_values(n, p):
    """Possible absolute values of an off-diagonal entry of S^2 when S^2 = 0 (mod p^2), S of order n."""
    q = p * p
    return sorted({abs(x) for x in range(-(n - 2), n - 1) if x % q == 0 and (x - (n - 2)) % 2 == 0})


def part_B():
    print('B. The two pinned orders')
    ok = True
    rows = []
    for p in (3, 5, 7, 11, 13, 41):
        pinned = [k for k in range(1, 8) if len(abs_values(1 + k * p * p, p)) == 1]
        sq = is_square(2 * (p * p + 1))
        rows.append(f'p={p}: pinned k={pinned}, 2(p^2+1) square: {sq}')
        ok = ok and pinned == [1, 2] and abs_values(1 + p * p, p) == [0] and abs_values(1 + 2 * p * p, p) == [p * p]
    check('for n = 1 + k p^2 the congruence fixes |(S^2)_ij| exactly when k = 1 (value 0) or k = 2 (value p^2)', ok,
          '; '.join(rows[:3]))
    check('slot 2 needs 2(p^2 + 1) to be a square: among p = 3, 5, 7, 11, 13, 41 only p = 7 (100) and p = 41 (3364)',
          [p for p in (3, 5, 7, 11, 13, 41) if is_square(2 * (p * p + 1))] == [7, 41])
    seats = []
    for m in MEMBERS:
        P = params(m)
        for p in (3, 7):
            if P['d'] % p == 0:
                n = P['v'] + 1 if p == 3 else P['v']
                k = (n - 1) // (p * p)
                seats.append((P['v'], p, n, k))
    pinned = [(v, p, n) for v, p, n, k in seats if k in (1, 2)]
    check('the members in pinned slots are exactly 9 (bordered, n = 10 = 3^2 + 1, slot 1) and 99 (n = 99 = 2*7^2 + 1, '
          'slot 2); 243, 6273, 494019 are unpinned at every special prime',
          pinned == [(9, 3, 10), (99, 7, 99)], f'(v, p, n, k): {seats}')


# ------------------------------------------------------------------ C

def order10_search(pair_condition=True, limit=None):
    """Graphs on 9 points whose Seidel matrix, bordered by an isolated point 0, has S^2 = 0 (mod 3).
    Without the pair condition only the degree condition (deg = 1 mod 3) is imposed; limit stops early."""
    N = 9
    FULL = (1 << N) - 1
    rows = [0] * N
    sols = []

    def pair_ok(y, z):
        a = (rows[y] >> z) & 1
        diff = ((rows[y] ^ rows[z]) & FULL & ~((1 << y) | (1 << z))).bit_count()
        cnt = diff if a == 0 else (N - 2 - diff)
        return (a + cnt) % 3 == 1

    def rec(i):
        if limit is not None and len(sols) >= limit:
            return
        if i == N:
            sols.append(tuple(rows))
            return
        fixed = rows[i]
        free = list(range(i + 1, N))
        dfix = fixed.bit_count()
        for r in range(len(free) + 1):
            if (dfix + r) % 3 != 1:
                continue
            for sub in itertools.combinations(free, r):
                mrow = fixed
                for j in sub:
                    mrow |= 1 << j
                rows[i] = mrow
                for j in sub:
                    rows[j] |= 1 << i
                if not pair_condition or all(pair_ok(i, j) for j in range(i)):
                    rec(i + 1)
                for j in sub:
                    rows[j] &= ~(1 << i)
                rows[i] = fixed

    rec(0)
    return sols


def hermitian_quadric_gram(p):
    """Gram matrix N(det[v w]) of the p^2 + 1 points of PG(1, p^2), i.e. of the elliptic quadric Q-(3, p)."""
    elems, idx, sub, mul, squares = M.gf_p2(p)
    q = p * p
    norm = [(a * a + b * b) % p for (a, b) in elems]
    G = np.zeros((q + 1, q + 1), dtype=np.int64)
    G[0, 1:] = 1
    G[1:, 0] = 1
    for x in range(q):
        for y in range(q):
            if x != y:
                G[1 + x, 1 + y] = norm[sub(x, y)]
    return G


def part_C():
    print('C. Order 10: the first digit already fixes the smallest 3-world member')
    sols = order10_search(True)

    def grid_like(r):
        A = np.array([[(r[i] >> j) & 1 for j in range(9)] for i in range(9)], dtype=np.int64)
        return is_srg(A, 4, 1, 2)

    check('Seidel matrices of order 10 with S^2 = 0 (mod 3), point 0 isolated: exactly 5040 = 10!/720 labelled '
          'solutions, every one a 3 x 3 grid (so S^2 = 9 I)', len(sols) == 5040 and all(grid_like(s) for s in sols),
          f'{len(sols)} solutions')
    ctrl = order10_search(False, limit=2000)
    nonreg = sum(1 for s in ctrl if len({r.bit_count() for r in s}) > 1)
    check('control: with only the degree condition the same search finds non-regular graphs', nonreg > 0,
          f'first {len(ctrl)} graphs found, {nonreg} non-regular')
    # geometry used in the proof
    G3 = hermitian_quadric_gram(3)
    off = ~np.eye(10, dtype=bool)
    check('the elliptic quadric Q-(3,3): 10 points, pairwise non-orthogonal, spanning a 4-space of elliptic type',
          bool((G3[off] % 3 != 0).all()) and frame(G3, 3)[0] == 4 and frame(G3, 3)[2] == 'elliptic')
    pts = [v for v in itertools.product(range(3), repeat=4)
           if any(v) and next(x for x in v if x) == 1 and (v[0] * v[1] + v[2] * v[3]) % 3 == 0]

    def bil(u, w):
        return (u[0] * w[1] + u[1] * w[0] + u[2] * w[3] + u[3] * w[2]) % 3
    best = max(r for r in range(1, 8)
               if any(all(bil(u, w) for u, w in itertools.combinations(cset, 2))
                      for cset in itertools.combinations(pts, r)))
    check('the hyperbolic quadric Q+(3,3): 16 points, at most 4 pairwise non-orthogonal', len(pts) == 16 and best == 4)
    conic = [v for v in itertools.product(range(3), repeat=3)
             if any(v) and next(x for x in v if x) == 1 and (v[0] * v[1] + v[2] * v[2]) % 3 == 0]
    check('a conic of PG(2,3) has 4 points', len(conic) == 4)
    check('the standard form on F_3^10 is elliptic, so its Witt index is 4 and a self-orthogonal code has dimension '
          'at most 4', frame(np.eye(10, dtype=np.int64), 3)[2] == 'elliptic')
    Q9, _, _ = M.paley_seidel(3)
    C10 = bordered(Q9)
    fc = frame(C10, 3)
    check('the conference matrix of order 10 has frame dimension 4, elliptic', fc[0] == 4 and fc[2] == 'elliptic', f'{fc}')
    # the 7-world's slot 1 (order 50), Cayley descendants only
    res = {name: cayley49_search(group) for name, group in (('Z7^2', 'Z7xZ7'), ('Z49', 'Z49'))}
    n_sol, all_conf = res['Z7^2']
    check('order 50, p = 7, Cayley descendants: among all 2^24 symmetric connection sets on Z_7^2 and on Z_49, those whose '
          'bordered Seidel matrix has S^2 = 0 (mod 7) are exactly the 70 nets of 4 of the 8 directions of AG(2,7), all '
          'conference (S^2 = 49 I); none on Z_49', n_sol == 70 and all_conf and res['Z49'][0] == 0,
          f'Z7^2: {n_sol} (all conference: {all_conf}); Z49: {res["Z49"][0]}')


def cayley49_search(group):
    """All symmetric D in G \\ 0 (|G| = 49) with |D| = 3, and |D cap (D + g)| = 4 or 5 (mod 7) as g is or is not in D:
    exactly the Cayley graphs whose Seidel matrix, bordered by an isolated point, has S^2 = 0 (mod 7).
    Returns (number found, whether every one is srg(49,24,11,12), i.e. S^2 = 49 I)."""
    if group == 'Z7xZ7':
        pts = [(x, y) for x in range(7) for y in range(7)]
        add = lambda u, w: ((u[0] + w[0]) % 7, (u[1] + w[1]) % 7)       # noqa: E731
        neg = lambda u: ((-u[0]) % 7, (-u[1]) % 7)                      # noqa: E731
    else:
        pts = list(range(49))
        add = lambda u, w: (u + w) % 49                                # noqa: E731
        neg = lambda u: (-u) % 49                                      # noqa: E731
    idx = {v: i for i, v in enumerate(pts)}
    pairs, seen = [], set()
    for v in pts[1:]:
        if v not in seen:
            seen |= {v, neg(v)}
            pairs.append((idx[v], idx[neg(v)]))
    P2I = np.zeros((24, 49), dtype=np.int16)
    for k, (a, b) in enumerate(pairs):
        P2I[k, a] = P2I[k, b] = 1
    sub = np.array([[idx[add(g, neg(a))] for a in pts] for g in pts])
    sols = []
    for r in (5, 12, 19):                       # |D| = 2r = 3 (mod 7)
        combs = itertools.combinations(range(24), r)
        while True:
            chunk = list(itertools.islice(combs, 200000))
            if not chunk:
                break
            X = np.zeros((len(chunk), 24), dtype=np.int16)
            X[np.repeat(np.arange(len(chunk)), r), np.array(chunk).ravel()] = 1
            Ind = X @ P2I
            ok = np.ones(len(chunk), dtype=bool)
            for g in range(1, 49):
                ok &= (Ind * Ind[:, sub[g]]).sum(1) % 7 == np.where(Ind[:, g] == 1, 4, 5)
                if not ok.any():
                    break
            sols += [np.nonzero(Ind[i])[0] for i in np.nonzero(ok)[0]]
    all_conf = True
    for Dset in sols:
        A = np.zeros((49, 49), dtype=np.int64)
        for i in range(49):
            for g in Dset:
                A[i, idx[add(pts[i], pts[g])]] = 1
        S = bordered(seidel(A))
        all_conf = all_conf and bool((S @ S == 49 * np.eye(50, dtype=np.int64)).all())
    return len(sols), all_conf


# ------------------------------------------------------------------ D

def part_D():
    print('D. Why F_3 is different: the quadratic character')
    for p in (3, 7, 11):
        G = hermitian_quadric_gram(p)
        n = p * p + 1
        h = (p - 1) // 2
        Gh = np.vectorize(lambda t: pow(int(t), h, p))(G)
        Q, _, _ = M.paley_seidel(p)
        target = bordered(-Q)                      # = -D C D with C the Paley conference matrix
        gf = frame(G, p)
        cr = frame(bordered(Q), p)[0]
        check(f'p = {p}: Q-(3,{p}) has rank 4 (elliptic); its Gram matrix to the entrywise power {h} is the Paley '
              f'conference matrix of order {n} up to sign and switching; that matrix has p-rank {cr} = ((p+1)/2)^2',
              gf[0] == 4 and gf[2] == 'elliptic' and not ((Gh - target) % p).any() and cr == ((p + 1) // 2) ** 2)

    def rescalable(G, p):
        h = (p - 1) // 2
        if h == 1:
            return True
        gen = next(g for g in range(2, p) if len({pow(g, k, p) for k in range(p - 1)}) == p - 1)
        dlog = {pow(gen, k, p): k % h for k in range(p - 1)}
        n = G.shape[0]
        rows, rhs = [], []
        for x in range(n):
            for y in range(x + 1, n):
                r = [0] * n
                r[x] = 1
                r[y] = 1
                rows.append(r)
                rhs.append(-dlog[int(G[x, y]) % p])
        return solve_mod(rows, rhs, h) is not None

    tight = {}
    for p in (3, 7, 11, 19, 23):
        h = (p - 1) // 2
        bound = (h + 3) * (h + 2) * (h + 1) // 6 - (h + 1) * h * (h - 1) // 6     # degree-h forms mod the quadric
        witt = (p * p - 1) // 2 if p % 4 == 3 else (p * p + 1) // 2
        tight[p] = (bound == (h + 1) ** 2, bound == witt)
    check('rank bound: C(h+3,3) - C(h+1,3) = (h+1)^2 (degree-h forms on the quadric); it equals the Witt index '
          '(p^2 -+ 1)/2 of F_p^(p^2+1) only at p = 3, since (p - 3)(p + 1) = 0 there: only at 3 is the conference code '
          'a maximal self-orthogonal code', all(t[0] for t in tight.values())
          and [p for p, t in tight.items() if t[1]] == [3], f'{tight}')
    res = {p: rescalable(hermitian_quadric_gram(p), p) for p in (3, 7, 11)}
    check('the elliptic quadric Q-(3,p) can be rescaled to a +-1 Gram matrix at p = 3 (every nonzero element of F_3 '
          'is +-1) and cannot at p = 7 or p = 11 (the phases in F_p^*/{+-1} admit no correction)',
          res == {3: True, 7: False, 11: False}, f'{res}')
    # positive control for the solver: a +-1 matrix disguised by a random diagonal rescaling is detected
    rng = np.random.default_rng(7)
    Q49, _, _ = M.paley_seidel(7)
    C50 = bordered(Q49) % 7
    dvec = rng.integers(1, 7, size=50)
    disguised = (np.outer(dvec, dvec) * C50) % 7
    np.fill_diagonal(disguised, 0)
    check('control: a rescaled +-1 matrix is recognised as rescalable', rescalable(disguised, 7))


# ------------------------------------------------------------------ E

def blockdiag(X, Y):
    n1, n2 = X.shape[0], Y.shape[0]
    Z = np.zeros((n1 + n2, n1 + n2), dtype=np.int64)
    Z[:n1, :n1] = X
    Z[n1:, n1:] = Y
    return Z


def part_E():
    print('E. The same construction at 3 and at 7: slot 1, and a glued impostor in slot 2')
    out = {}
    expected = {3: ((10, 6, 3, 4), 'T(5), the complement of the Petersen graph'),
                7: ((50, 28, 15, 16), 'the complement of srg(50,21,8,9)'),
                11: ((122, 66, 35, 36), 'a regular graph in the conference two-graph of order 122')}
    for p in (3, 7, 11):
        q = p * p
        Q, elems, _ = M.paley_seidel(p)
        Iq, Jq = np.eye(q, dtype=np.int64), np.ones((q, q), dtype=np.int64)
        Ap = (Q == -1).astype(np.int64)
        r, s = (p - 1) // 2, -(p + 1) // 2
        lam, mu = (q - 5) // 4, (q - 1) // 4
        C = bordered(Q)
        check(f'p = {p}: Paley({q}) is srg({q},{(q - 1) // 2},{lam},{mu}) with Q^2 = {q} I - J; with one more point, '
              f'C^2 = {q} I (the conference matrix of order {q + 1}, slot 1)',
              is_srg(Ap, (q - 1) // 2, lam, mu) and (Q @ Q == q * Iq - Jq).all()
              and (C @ C == q * np.eye(q + 1, dtype=np.int64)).all())
        inT = np.array([elems[x][1] < (p - 1) // 2 for x in range(q)])     # (p-1)/2 parallel lines
        a = np.concatenate(([-1], np.where(inT, -1, 1)))
        D = np.diag(a)
        G1 = (seidel(np.zeros((q + 1, q + 1), dtype=np.int64)) - D @ C @ D) // 2   # A = (J - I - S)/2
        (v1, k1, l1, m1), name = expected[p]
        lines = 'one line' if p == 3 else f'{(p - 1) // 2} parallel lines'
        check(f'p = {p}: a = (-1, 1 - 2*1_T), T = {lines} of F_{q} in a square direction, has '
              f'C a = -{p} a; switching C by a gives srg{(v1, k1, l1, m1)}, {name}',
              (C @ a == -p * a).all() and is_srg(G1, k1, l1, m1))
        n = 2 * q + 1
        S = np.zeros((n, n), dtype=np.int64)
        S[:q + 1, :q + 1] = C
        S[:q + 1, q + 1:] = np.outer(a, np.ones(q, dtype=np.int64))
        S[q + 1:, :q + 1] = np.outer(np.ones(q, dtype=np.int64), a)
        S[q + 1:, q + 1:] = Q
        AU = blockdiag(G1, Ap)
        SU = seidel(AU)
        Dn = np.diag(np.concatenate((a, np.ones(q, dtype=np.int64))))
        I1, J1 = np.eye(q + 1, dtype=np.int64), np.ones((q + 1, q + 1), dtype=np.int64)
        J12 = np.ones((q + 1, q), dtype=np.int64)
        target = np.block([[q * (I1 + J1), -p * J12], [-p * J12.T, q * (Iq + Jq)]])
        SU2 = SU @ SU
        check(f'p = {p}: [[C, a j^T], [j a^T, Q]] (order {n} = 2*{q} + 1) is switching equivalent to the Seidel matrix '
              f'of the disjoint union srg{(v1, k1, l1, m1)} + Paley({q}), whose square is '
              f'[[{q}(I + J), -{p}J], [-{p}J, {q}(I + J)]]: zero mod {p}, not mod {q}',
              (Dn @ S @ Dn == SU).all() and (SU2 == target).all() and not (SU2 % p).any() and bool((SU2 % q).any()))
        Mq = (AU - r * np.eye(n, dtype=np.int64)) @ (AU - s * np.eye(n, dtype=np.int64))
        al, be = (k1 - r) * (k1 - s) // (q + 1), ((q - 1) // 2 - r) * ((q - 1) // 2 - s) // q
        check(f'p = {p}: so the impostor has the local eigenvalues {r}, {s} of a slot-2 member on a subspace of '
              f'codimension 2: (A - {r}I)(A + {-s}I) = {al} J + {be} J (blockwise), rank 2',
              (Mq == blockdiag(al * J1, be * Jq)).all() and al != 0 and be != 0)
        fU, r1, r2 = frame(SU, p), rank_rect(D @ C @ D, p), rank_rect(Q, p)
        check(f'p = {p}: the impostor\'s frame over F_{p} has dimension rank(piece 1) + rank(piece 2) = {r1} + {r2} = '
              f'2((p+1)/2)^2, type {fU[2]}', fU[0] == r1 + r2 == 2 * ((p + 1) // 2) ** 2, f'{fU}')
        out[p] = S
    check('at p = 3 slot 2 is empty at the second digit: order 19 pins (S^2)_ij = +-9, and then sigma^2 = 2*9*10 = 180 '
          'would have to be a square (MOD7_CODE.md Remark 3.4)', abs_values(19, 3) == [9] and not is_square(180))
    conf = [m for m in range(1, 2001) if 2 * (2 * m) == (2 * m * m + 1) - 1]
    check('the only member that is a conference graph (k = (v - 1)/2) is the grid: 2m = m^2 forces m = 2', conf == [2])
    return out[7]


# ------------------------------------------------------------------ F

def part_F(paley_S):
    print('F. Shapes of the defect S^2 - d^2 I')
    A9, _ = grid9()
    B9 = bordered(seidel(A9))
    check('3 x 3 grid, bordered: B^2 - 9 I = 0 (rank 0; a regular two-graph)',
          not (B9 @ B9 - 9 * np.eye(10, dtype=np.int64)).any())
    Ab, _, _ = bvls()
    Bb = bordered(seidel(Ab))
    D = Bb @ Bb - 81 * np.eye(244, dtype=np.int64)
    e0 = np.zeros(244, dtype=np.int64)
    e0[0] = 1
    jj = np.concatenate(([0], np.ones(243, dtype=np.int64)))
    explicit = 162 * np.outer(e0, e0) + 198 * (np.outer(e0, jj) + np.outer(jj, e0)) + 162 * np.outer(jj, jj)
    act = (Bb @ e0 == jj).all() and (Bb @ jj == 243 * e0 + 198 * jj).all()
    disc = 198 ** 2 + 4 * 243
    check('BvLS, bordered: B^2 - 81 I = 162 e e^T + 198 (e j^T + j e^T) + 162 j j^T on span{e_inf, (0, j)}, rank 2 '
          '(162^2 != 198^2); B acts there by [[0, 243], [1, 198]]', (D == explicit).all() and act and 162 ** 2 != 198 ** 2)
    check('so B has eigenvalues +-9 and the two irrational roots of x^2 - 198 x - 243 (discriminant 40176, not a square)',
          not is_square(disc) and disc == 40176)
    u = np.concatenate((paley_S[50, :50], np.zeros(49, dtype=np.int64)))              # (a, 0): a is row 50, cols 0..49
    w = np.concatenate((np.zeros(50, dtype=np.int64), np.ones(49, dtype=np.int64)))  # (0, j)
    D99 = paley_S @ paley_S - 49 * np.eye(99, dtype=np.int64)
    expl99 = 49 * np.outer(u, u) + 49 * np.outer(w, w) - 7 * (np.outer(u, w) + np.outer(w, u))
    check('the Paley example on 99 points: S^2 - 49 I = 49 uu^T + 49 ww^T - 7 (uw^T + wu^T) with u = (a, 0), '
          'w = (0, j): rank 2', (D99 == expl99).all())
    check('for a member S^2 - d^2 I = c J has rank 1, for all five parameter sets (c != 0)',
          all(params(m)['c'] != 0 for m in MEMBERS))
    # bordered 3-world members: B^2 - d^2 I = 2(m-2)^2 e e^T + 2m(m-2)(e j^T + j e^T) + 2(m-2)^2 j j^T
    rows = []
    ok = True
    for m in (2, 11, 56, 497):
        P = params(m)
        K = [[P['v'] - P['d'] ** 2, P['sigma']], [P['sigma'], P['c'] + 1]]
        det = K[0][0] * K[1][1] - K[0][1] ** 2
        disc = P['sigma'] ** 2 + 4 * P['v']
        sq = is_square(disc)
        rows.append(f"m={m}: det={det}, disc={disc}{' (square)' if sq else ''}")
        ok = ok and K[0][0] == K[1][1] == 2 * (m - 2) ** 2 and det == -16 * (m - 2) ** 2 * (m - 1) \
            and disc == 4 * ((m - 1) ** 4 + 4 * m) and (sq == (m == 2))
    check('bordered 3-world members: the defect has coefficient matrix [[2(m-2)^2, 2m(m-2)], [2m(m-2), 2(m-2)^2]] with '
          'determinant -16(m-2)^2(m-1): rank 0 for the grid, rank 2 for 243, 6273, 494019, with the two extra '
          'eigenvalues of B irrational (discriminant 4((m-1)^4 + 4m))', ok, '; '.join(rows[:2]))
    # which disjoint unions of two regular graphs with Seidel eigenvalues +-p on j-perp fit a pinned slot?
    def splits(n, p):
        q = p * p
        out = []
        for n1 in range(1, n // 2 + 1):
            n2 = n - n1
            s1, s2 = q + n1 * (n1 - 1 - q), q + n2 * (n2 - 1 - q)
            if s1 < 0 or s2 < 0:
                continue
            r1, r2 = math.isqrt(s1), math.isqrt(s2)
            if r1 * r1 == s1 and r2 * r2 == s2 and (n - 1 - q) % p == 0 and ((r1 + r2) % p == 0 or (r1 - r2) % p == 0):
                out.append((n1, n2))
        return out
    ok, rows = True, []
    for p in (3, 5, 7, 11, 13):
        q = p * p
        s1, s2 = splits(q + 1, p), splits(2 * q + 1, p)
        k1 = is_square(2 * q - 1)
        rows.append(f'p={p}: slot 1 {s1}, slot 2 {s2}')
        ok = ok and s1 == [(1, q)] and s2 == ([(1, 2 * q)] if k1 else []) + [(q, q + 1)]
    check('a disjoint union of two regular graphs whose Seidel matrices have eigenvalues +-p on j-perp: in slot 1 the only '
          'split is 1 + p^2 (a point and a conference graph: the conference matrix itself); in slot 2 it is '
          '(p^2 + 1) + p^2 (the impostor above), plus 1 + 2p^2 when 2p^2 - 1 is a square (p = 5: the Hoffman-Singleton '
          'graph)', ok, '; '.join(rows[:3]))


# ------------------------------------------------------------------ G

def part_G(graphs243):
    print('G. Frames over F_3 of the known 243-graphs (the unpinned member of the 3-world)')
    Ab, _, _ = bvls()
    fb = frame(bordered(seidel(Ab)), 3)
    check('BvLS (built here from the Golay code): frame of the bordered two-graph has dimension 67', fb[0] == 67, f'{fb}')
    if not graphs243:
        print('  (no directory of 243-graphs given; only BvLS checked)')
        return
    dims = []
    for name, A in graphs243:
        assert is_srg(A, 22, 1, 2), name
        f = frame(bordered(seidel(A)), 3)
        dims.append(f[0])
        print(f'    {name}: srg(243,22,1,2); frame dimension {f[0]}, {f[2]}')
    check(f'the {len(graphs243)} graphs are srg(243,22,1,2) with frames of {len(set(dims))} different dimensions',
          len(graphs243) == 8 and sorted(dims) == [67, 81, 84, 86, 90, 90, 94, 95], f'{sorted(dims)}')


# ------------------------------------------------------------------ H

def quotient(A, labels, k):
    cells = [np.where(labels == c)[0] for c in range(k)]
    Q = np.zeros((k, k), dtype=np.int64)
    for a in range(k):
        for b in range(k):
            vals = set(A[np.ix_(cells[a], cells[b])].sum(1).tolist())
            if len(vals) != 1:
                return None
            Q[a, b] = vals.pop()
    return Q


def part_H():
    print('H. The 3-row as exact dilations (Cayley quotients)')
    A, V, cols = bvls()
    I3, J3 = np.eye(3, dtype=np.int64), np.ones((3, 3), dtype=np.int64)
    K3 = J3 - I3
    kinds = Counter()
    for c in V:
        if not any(c) or next(x for x in c if x) != 1:
            continue
        lab = np.array([sum(a * b for a, b in zip(c, v)) % 3 for v in V])
        Q = quotient(A, lab, 3)
        wt = sum(1 for h in cols if sum(a * b for a, b in zip(c, h)) % 3)
        if Q is not None and (Q == 4 * I3 + 9 * K3).all():
            kinds[('4I + 9 A(K3)', wt)] += 1
        elif Q is not None and (Q == 4 * I3 + 6 * J3).all():
            kinds[('4I + 6J', wt)] += 1
        else:
            kinds[('other', wt)] += 1
    check('BvLS onto 3 cells: 55 quotients equal 4 I + 9 A(K3) (functional of weight 9), the other 66 equal 4 I + 6 J '
          '(weight 6). So A = 4 I + 9 A(K3) holds exactly as a quotient: 243 is the line dilated by 9',
          kinds == Counter({('4I + 9 A(K3)', 9): 55, ('4I + 6J', 6): 66}), f'{dict(kinds)}')
    G9, pts = grid9()
    target = np.eye(9, dtype=np.int64) + 3 * G9 + np.ones((9, 9), dtype=np.int64)
    Vn = np.array(V, dtype=np.int64)
    Hc = np.array(cols, dtype=np.int64)

    def wt(c):
        return int(((Hc @ np.array(c)) % 3 != 0).sum())
    found = False
    six = [c for c in V if any(c) and wt(c) == 6]
    for c1, c2 in itertools.combinations(six, 2):
        s, t = tuple((x + y) % 3 for x, y in zip(c1, c2)), tuple((x - y) % 3 for x, y in zip(c1, c2))
        if not any(s) or not any(t) or wt(s) != 9 or wt(t) != 9:
            continue
        lab1, lab2 = (Vn @ np.array(c1)) % 3, (Vn @ np.array(c2)) % 3
        Q = quotient(A, lab1 * 3 + lab2, 9)
        if Q is not None and (Q == target).all():
            found = True
            break
    check('BvLS onto 9 cells: a quotient equal to I + 3 A(grid) + J exists (243 is the grid dilated by 3, up to J)', found)
    lab = np.array([(a - b) % 3 for (a, b) in pts])
    Qd = quotient(G9, lab, 3)
    lab_rows = np.array([b for (a, b) in pts])
    Qr = quotient(G9, lab_rows, 3)
    check('the grid onto 3 cells: 2 A(K3) = I + 3 A(K3) - J by the diagonal subgroup, and I + J by the rows',
          Qd is not None and (Qd == 2 * K3).all() and Qr is not None and (Qr == I3 + J3).all())
    # the 7-row: a 99-graph onto 3 equal cells
    triples = [(14, 3, -4), (14, 3, 3), (14, -4, -4)]       # 14 simple, the other two in {3, -4}
    allowed = {(t[0] + t[1] + t[2], t[0] * t[1] + t[0] * t[2] + t[1] * t[2], t[0] * t[1] * t[2]) for t in triples}
    found = set()
    for b, c, e in itertools.product(range(15), repeat=3):
        a_, d_, f_ = 14 - b - c, 14 - b - e, 14 - c - e
        if min(a_, d_, f_) < 0:
            continue
        Qm = [[a_, b, c], [b, d_, e], [c, e, f_]]
        tr = a_ + d_ + f_
        m2 = a_ * d_ - b * b + a_ * f_ - c * c + d_ * f_ - e * e
        det = (a_ * (d_ * f_ - e * e) - b * (b * f_ - e * c) + c * (b * e - d_ * c))
        if (tr, m2, det) in allowed:                      # det(xI - Q) = x^3 - tr x^2 + m2 x - det
            found.add(tuple(map(tuple, Qm)))
    dil = tuple(map(tuple, (3 * I3 + 7 * K3 - J3).tolist()))
    check('a 99-graph onto 3 equal cells: the only symmetric quotient with row sums 14 and eigenvalues in {14, 3, -4} is '
          '[[2,6,6],[6,2,6],[6,6,2]] = 3 I + 7 A(K3) - J, the dilation of the line by 7 (the partition itself is the '
          "earlier work's case (B); whether a 99-graph has one is not known)", found == {dil}, f'{sorted(found)}')


def main():
    graphs243 = load_243(sys.argv[1] if len(sys.argv) > 1 else None)
    part_A(graphs243)
    part_B()
    part_C()
    part_D()
    S = part_E()
    part_F(S)
    part_G(graphs243)
    part_H()
    print()
    if FAILS:
        print(f'{len(FAILS)} FAIL(S):', *FAILS, sep='\n  ')
        sys.exit(1)
    print('all checks PASS')


if __name__ == '__main__':
    main()
