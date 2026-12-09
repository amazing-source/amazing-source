"""DESCENT.md Part 2: exact checks for the calibration of the descent in the 50-world.

Every check can fail. Each line ends in PASS or FAIL; the script exits 1 on any FAIL. Lines marked INFO are
observations printed for the record. All decisions are exact: integer matrices, flint (exact HNF, LLL, ranks
mod 7), and a Fincke-Pohst enumeration whose bounds are decided in rational arithmetic (floats only propose a
candidate window, which is widened and then filtered exactly).

  The 50-world: integer V (50 x 50) with V^T V = 49 I. Excess E(V) = sum |v|(|v| - 1); E = 0 exactly for the
  conference matrices of order 50 (up to a column permutation). The walk moves by integral reflections
  s_r V = V - (14/|r|^2) r (V^T r / 7)^T with |r|^2 in {7, 14} and V^T r = 0 mod 7.

  D2. (a) The Paley conference matrix C (q = 49): symmetric, zero diagonal, C^2 = 49 I, rank_7 C = 16.
          7I has excess 2100, the largest possible.
      (b) Code dynamics (Lemma 6.1): every move changes the 7-rank by exactly one. If r mod 7 is not in C_V the
          rank goes up and the new code is C_V + <r mod 7>; if it is ("in-code"), the rank goes down and the new
          code is a hyperplane of C_V. Checked on random moves, with the identity behind it: u = V^T r/7 lies in
          the row code mod 7 exactly when r lies in the column code.
      (c) The code lattice C_C + 7Z^50 of the Paley code has minimum norm 42 (2800 vectors up to sign), so no
          matrix with the Paley code has an in-code move. Every reflection neighbour of C has 7-rank 17, and
          every reflection path from 7I to C (up to signed permutations) has at least 18 steps.
      (d) The reflection neighbours of C: 37800 vectors of norm 14 (none of norm 7), all +-1 vectors on 14
          coordinates and eigenvectors of C (18900 for each eigenvalue +-7); each neighbour C -+ r r^T has
          excess 84 and 7-rank 17.
      (e) Spinor parity (Proposition 6.4): the -7 eigenspace lattice of C has rank 25 and determinant 2 * 7^16;
          its 7-adic valuation equals rank_7 C (checked also on symmetric matrices built from doors). Since
          25 and 16 have different parity, C itself is not reachable from 7I (only DCP with det D det P = -1).
      (f) The 99-world start: the simplex of FREY_SEARCH.md Theorem 4.3 has 7-rank 16 and excess 3724. Lemma 6.1
          is checked there too (V V^T = 49 I + t t^T), on a short walk of moves taken from the LLL basis of L_V.
      (g) Counting: the numbers r_n(7) + r_n(14) of integer vectors of norm 7 and 14 (n = 50, 99), by two
          independent methods; the random-code expectation (r_n(7) + r_n(14)) / (2 * 7^rho) is printed.

Usage: python3 -I descent_calibration.py          (about 7 minutes; writes nothing, prints the report)
       python3 -I descent_calibration.py --fast   (about 2 minutes: D2(d) by a float enumeration, checked exactly)
"""
import math
import random
import sys
import time
from fractions import Fraction as Fr
from math import comb, factorial

import flint
import numpy as np

FAILS = []


def check(label, ok, detail=''):
    print(f'  [{"PASS" if ok else "FAIL"}] {label}' + (f'  ({detail})' if detail else ''))
    if not ok:
        FAILS.append(label)


def info(label):
    print(f'  [INFO] {label}')


P = 7


# ---------------------------------------------------------------- objects

def paley_conference50():
    """C = [[0, 1^T], [1, Q]] with Q_xy = chi(y - x) on F_49 = F_7[i], i^2 = -1; chi(z) = N(z)^3 in F_7."""
    els = [(a, b) for a in range(7) for b in range(7)]

    def chi(z):
        a, b = z
        if a == 0 and b == 0:
            return 0
        return 1 if pow((a * a + b * b) % 7, 3, 7) == 1 else -1
    Q = np.array([[chi(((y[0] - x[0]) % 7, (y[1] - x[1]) % 7)) for y in els] for x in els], dtype=np.int64)
    C = np.zeros((50, 50), dtype=np.int64)
    C[0, 1:] = 1
    C[1:, 0] = 1
    C[1:, 1:] = Q
    return C


def frey_simplex(C):
    """FREY_SEARCH.md Theorem 4.3 with A the Paley(49) adjacency matrix."""
    Q = C[1:, 1:]
    I49, J49 = np.eye(49, dtype=np.int64), np.ones((49, 49), dtype=np.int64)
    A = (J49 - I49 - Q) // 2
    one = np.ones((49, 1), dtype=np.int64)
    return np.vstack([np.hstack([np.zeros((1, 1), dtype=np.int64), 5 * one.T, 5 * one.T]),
                      np.hstack([one, 4 * I49 + A, A - 3 * I49]),
                      np.hstack([one, A - 3 * I49, 4 * I49 + A])])


def excess(V):
    a = np.abs(V)
    return int(np.sum(a * (a - 1)))


def nmod(M):
    return flint.nmod_mat([[int(x) % P for x in row] for row in np.asarray(M).tolist()], P)


def rank7(M):
    return nmod(M).rank()


def code_basis(V):
    """basis (rows, entries 0..6) of the column space of V mod 7"""
    R = nmod(np.asarray(V).T).rref()[0]
    rows = [[int(R[i, j]) for j in range(R.ncols())] for i in range(R.nrows())]
    return [r for r in rows if any(r)]


def kernel7(M):
    """basis (rows, lifted to [-3, 3]) of {r : M r = 0 mod 7}"""
    X, nullity = nmod(M).nullspace()
    out = []
    for j in range(nullity):
        v = [int(X[i, j]) for i in range(X.nrows())]
        out.append([x - P if x > P // 2 else x for x in v])
    return out


def hnf_rows(gens):
    H = flint.fmpz_mat([list(map(int, g)) for g in gens]).hnf()
    return [[int(x) for x in row] for row in H.tolist() if any(int(y) for y in row)]


def lll(rows):
    B = flint.fmpz_mat([list(map(int, r)) for r in rows]).lll()
    return [[int(x) for x in row] for row in B.tolist()]


def lattice_from_code(gens, n):
    """LLL basis of span(gens) + 7 Z^n"""
    return lll(hnf_rows([list(g) for g in gens] + [[P if i == j else 0 for j in range(n)] for i in range(n)]))


def reflection_lattice(V):
    """LLL basis of L_V = {r : V^T r = 0 mod 7}"""
    return lattice_from_code(kernel7(np.asarray(V).T), V.shape[0])


def kernel_lattice(M):
    """LLL basis of {x in Z^n : M x = 0} (exact)"""
    n = M.shape[1]
    A = flint.fmpz_mat([list(map(int, np.asarray(M).T.tolist()[i])) + [1 if j == i else 0 for j in range(n)]
                        for i in range(n)])
    H = A.hnf()
    m = M.shape[0]
    rows = [[int(x) for x in H.tolist()[i]] for i in range(n)]
    ker = [r[m:] for r in rows if not any(r[:m])]
    return lll(ker)


def gram_det(B):
    return int(flint.fmpz_mat([[sum(a * b for a, b in zip(x, y)) for y in B] for x in B]).det())


# ---------------------------------------------------------------- exact enumeration

def gso(B):
    n = len(B)
    G = [[sum(a * b for a, b in zip(B[i], B[j])) for j in range(n)] for i in range(n)]
    mu = [[Fr(0)] * n for _ in range(n)]
    bs = [Fr(0)] * n
    for i in range(n):
        for j in range(i):
            mu[i][j] = (Fr(G[i][j]) - sum(mu[j][k] * mu[i][k] * bs[k] for k in range(j))) / bs[j]
        bs[i] = Fr(G[i][i]) - sum(mu[i][k] ** 2 * bs[k] for k in range(i))
    return mu, bs


def short_vectors(B, R2):
    """all nonzero lattice vectors of norm <= R2, one of each pair +-v.  Exact: every comparison is rational."""
    n = len(B)
    mu, bs = gso(B)
    out = []
    x = [0] * n

    def rec(k, partial):
        c = -sum(mu[i][k] * x[i] for i in range(k + 1, n))
        T = (R2 - partial) / bs[k]
        if T < 0:
            return
        s, cf = math.sqrt(float(T)), float(c)
        for xk in range(math.floor(cf - s) - 2, math.ceil(cf + s) + 3):
            d = (xk - c) ** 2
            if d > T:
                continue
            x[k] = xk
            if k == 0:
                if any(x) and next(v for v in reversed(x) if v != 0) > 0:
                    out.append(tuple(x))
            else:
                rec(k - 1, partial + d * bs[k])
        x[k] = 0
    rec(n - 1, Fr(0))
    m = len(B[0])
    return [tuple(sum(xi * B[i][j] for i, xi in enumerate(xx)) for j in range(m)) for xx in out]


def float_short_vectors(B, R2, rng=None, max_out=None, node_limit=None, norms=None):
    """float Schnorr-Euchner, used only to PROPOSE vectors (each one is re-checked exactly by the caller)"""
    B = np.asarray(B, dtype=np.int64)
    n = B.shape[0]
    Bf = B.astype(float)
    Bs = np.zeros_like(Bf)
    mu = np.zeros((n, n))
    bn = np.zeros(n)
    for i in range(n):
        v = Bf[i].copy()
        for j in range(i):
            mu[i, j] = np.dot(Bf[i], Bs[j]) / bn[j]
            v -= mu[i, j] * Bs[j]
        Bs[i] = v
        bn[i] = np.dot(v, v)
    out = []
    x = [0] * n
    nodes = [0]

    def rec(k, partial):
        if (max_out and len(out) >= max_out) or (node_limit and nodes[0] > node_limit):
            return
        nodes[0] += 1
        c = -sum(mu[i, k] * x[i] for i in range(k + 1, n))
        rem = R2 + 0.5 - partial
        if rem < 0:
            return
        span = math.sqrt(rem / bn[k])
        opts = list(range(math.ceil(c - span), math.floor(c + span) + 1))
        if rng:
            rng.shuffle(opts)
        for xk in opts:
            x[k] = xk
            d = (xk - c) ** 2 * bn[k]
            if partial + d > R2 + 0.5:
                continue
            if k == 0:
                if any(x):
                    v = np.array(x, dtype=np.int64) @ B
                    if norms is None or int(v @ v) in norms:
                        out.append(v)
            else:
                rec(k - 1, partial + d)
        x[k] = 0
    rec(n - 1, 0.0)
    return out


def canon(r):
    r = [int(t) for t in r]
    for t in r:
        if t:
            return tuple(r) if t > 0 else tuple(-s for s in r)
    return tuple(r)


def reflect(V, r):
    r = np.asarray(r, dtype=np.int64)
    n2 = int(r @ r)
    w = V.T @ r
    assert n2 in (7, 14) and np.all(w % 7 == 0)
    return V - (14 // n2) * np.outer(r, w // 7)


def random_moves(V, rng, want=40):
    """some reflection vectors at V, each verified exactly"""
    B = reflection_lattice(V)
    perm = list(range(len(B)))
    rng.shuffle(perm)
    cand = float_short_vectors([B[i] for i in perm], 14, rng=rng, max_out=4 * want, node_limit=200000, norms=(7, 14))
    seen, out = set(), []
    for r in cand:
        r = np.asarray(r, dtype=np.int64)
        if int(r @ r) in (7, 14) and np.all((V.T @ r) % 7 == 0):
            c = canon(r)
            if c not in seen:
                seen.add(c)
                out.append(np.array(c, dtype=np.int64))
    return out[:want]


def pair_moves(V):
    """the reflection vectors among the LLL basis vectors of L_V and their sums and differences, each verified
    exactly (a quick source of moves in dimension 99, where the enumeration above is too slow; not all moves)"""
    B = np.array(reflection_lattice(V), dtype=np.int64)
    seen, out = set(), []
    for i in range(len(B)):
        for v in [B[i]] + [B[i] + s * B[j] for j in range(i + 1, len(B)) for s in (1, -1)]:
            if int(v @ v) in (7, 14) and np.all((V.T @ v) % 7 == 0):
                c = canon(v)
                if c not in seen:
                    seen.add(c)
                    out.append(np.array(c, dtype=np.int64))
    return out


# ---------------------------------------------------------------- D2(a)

def part_a(C):
    print('D2(a). The target and the start')
    n = 50
    check('C is symmetric with zero diagonal and +-1 off the diagonal',
          np.array_equal(C, C.T) and np.all(np.diag(C) == 0) and np.all(np.abs(C + np.eye(n, dtype=np.int64)) == 1))
    check('C^2 = 49 I (so C^T C = 49 I)', np.array_equal(C @ C, 49 * np.eye(n, dtype=np.int64)))
    check('excess(C) = 0 and excess(7I) = 2100 = 50 * 42', excess(C) == 0 and excess(7 * np.eye(n, dtype=np.int64)) == 2100)
    rho = rank7(C)
    check('rank_7 C = 16', rho == 16, f'rank {rho}')
    # 7I is the maximum: E = sum v^2 - ||V||_1 = 2450 - ||V||_1 and ||v||_1 >= ||v||_2 = 7 per column,
    # with equality iff v = +-7 e_i.  Check the identity on C and 7I.
    check('E(V) = 2450 - ||V||_1 on C and 7I (so E <= 2100, with equality only at 7 * signed permutations)',
          excess(C) == 2450 - int(np.abs(C).sum()) and excess(7 * np.eye(n, dtype=np.int64)) == 2450 - 350)
    return rho


# ---------------------------------------------------------------- D2(b)

def code_dynamics_trial(V, r):
    """returns (lemma prediction, actual rank change, containment ok, prediction ok, identity ok)"""
    u = (V.T @ r) // 7
    Vn = reflect(V, r)
    rho, rho_n = rank7(V), rank7(Vn)
    rho_vr = rank7(np.hstack([V, r[:, None]]))
    contain = rank7(np.hstack([V, r[:, None], Vn])) == rho_vr
    in_code = rho_vr == rho
    u_in_rows = rank7(np.vstack([V, u[None, :]])) == rho
    if in_code:
        pred, ok = 'in-code', rho_n == rho - 1 and rank7(np.hstack([V, Vn])) == rho
    else:
        pred, ok = 'up', rho_n == rho + 1
    return pred, rho_n - rho, contain, ok, u_in_rows == in_code


def part_b(C, movesC, seed=2026):
    print('D2(b). Code dynamics (Lemma 6.1) on random moves')
    rng = random.Random(seed)
    n = 50
    tallies = {'in-code': 0, 'up': 0}
    drops = 0
    allok = allcontain = allident = True
    trials = 0
    V = 7 * np.eye(n, dtype=np.int64)
    for step in range(30):                       # a random walk from 7I (dense lattices: random moves are easy to find)
        R = random_moves(V, rng, want=12)
        if not R:
            break
        for r in R[:4]:
            pred, d, contain, ok, ident = code_dynamics_trial(V, r)
            tallies[pred] += 1
            drops += d < 0
            allok &= ok
            allcontain &= contain
            allident &= ident
            trials += 1
        V = reflect(V, R[rng.randrange(len(R))])
    # near C: kick with doors of C that are still moves; test the undo move and the surviving doors
    MC = np.array(movesC, dtype=np.int64)

    def live_doors(V):
        return [MC[i] for i in np.nonzero(np.all((MC @ V) % 7 == 0, axis=1))[0]]
    for k in (1, 2, 3, 5, 8):
        V = C.copy()
        hist = []
        for _ in range(k):
            live = live_doors(V)
            r = live[rng.randrange(len(live))]
            hist.append(r)
            V = reflect(V, r)
        live = live_doors(V)
        rng.shuffle(live)
        for r in live[:24] + hist[-1:]:
            pred, d, contain, ok, ident = code_dynamics_trial(V, r)
            tallies[pred] += 1
            drops += d < 0
            allok &= ok
            allcontain &= contain
            allident &= ident
            trials += 1
    check('the new code lies in C_V + <r> for every tested move', allcontain, f'{trials} moves')
    check('u = V^T r/7 lies in the row code mod 7 exactly when r lies in the column code mod 7', allident)
    check('the rank change matches the lemma (not in-code: up by one; in-code: down by one, new code inside C_V)',
          allok, ', '.join(f'{k} {v}' for k, v in tallies.items()) + f'; rank drops {drops}')


# ---------------------------------------------------------------- D2(c)

def part_c(C):
    print('D2(c). The Paley code lattice and the 7-rank of the neighbours of C')
    n = 50
    CC = code_basis(C)
    check('the Paley code C_C (columns of C mod 7) has dimension 16 and is self-orthogonal',
          len(CC) == 16 and all(sum(a * b for a, b in zip(x, y)) % 7 == 0 for x in CC for y in CC))
    Lam = lattice_from_code(CC, n)
    check('C_C + 7Z^50 has determinant 7^(2*34) (index 7^34 in Z^50)', gram_det(Lam) == 7 ** 68)
    t = time.time()
    v35 = short_vectors(Lam, 35)
    check('C_C + 7Z^50 has no nonzero vector of norm <= 35 (exact enumeration)', len(v35) == 0, f'{time.time()-t:.0f}s')
    t = time.time()
    v42 = short_vectors(Lam, 42)
    norms = sorted(set(sum(a * a for a in w) for w in v42))
    check('its minimum norm is 42, attained by 2800 vectors up to sign', len(v42) == 2800 and norms == [42],
          f'{len(v42)} vectors, norms {norms}, {time.time()-t:.0f}s')
    # shear lattice (C/7)(C_C + 7Z^50) = {r in Z^50 : C r in 7 (C_C + 7 Z^50)}
    Bsh = [(C @ np.array(b, dtype=np.int64)) for b in Lam]
    integral = all(np.all(b % 7 == 0) for b in Bsh)
    Bsh = [list(map(int, b // 7)) for b in Bsh]
    inLC = all(np.all((C @ np.array(b)) % 7 == 0) for b in Bsh)
    ucode = all(rank7(np.vstack([np.array(CC), ((C @ np.array(b)) // 7)[None, :]])) == 16 for b in Bsh)
    check('(C/7)(C_C + 7Z^50) is integral, lies in L_C, and C r/7 mod 7 lies in C_C on it',
          integral and inLC and ucode)
    check('(C/7) maps the code lattice isometrically onto itself (same Gram matrix, same HNF): C/7 is an automorphism',
          hnf_rows(Bsh) == hnf_rows(Lam) and
          gram_det(Bsh) == gram_det(Lam)
          and all(sum(a * b for a, b in zip(Bsh[i], Bsh[j])) == sum(a * b for a, b in zip(Lam[i], Lam[j]))
                  for i in range(n) for j in range(i, n)))
    info('Hence (Lemma 6.1) no matrix with the Paley code has an in-code move: every reflection neighbour of C has '
         '7-rank exactly 17, and a path from 7I (7-rank 0) to C needs at least 17 + 1 = 18 steps; the same holds for '
         'every D C P (D, P signed permutations).')
    return CC


# ---------------------------------------------------------------- D2(d)

def part_d(C, exact):
    print('D2(d). The reflection neighbours of C')
    n = 50
    B = reflection_lattice(C)
    t = time.time()
    if exact:
        vecs = [np.array(v, dtype=np.int64) for v in short_vectors(B, 14)]
        how = 'exact enumeration'
    else:
        vecs = [np.asarray(v, dtype=np.int64) for v in float_short_vectors(B, 14)]
        how = 'float enumeration, every vector re-checked exactly; completeness not certified'
    vecs = list({canon(v): np.array(canon(v), dtype=np.int64) for v in vecs}.values())
    inL = all(np.all((C @ v) % 7 == 0) for v in vecs)
    from collections import Counter
    dist = Counter(int(v @ v) for v in vecs)
    (check if exact else lambda a, b, c='': info(f'{a}: {b} ({c})'))(
        'L_C has minimum norm 8; up to sign it has 350, 14700 and 37800 vectors of norms 8, 12, 14 and none of '
        'norm 7 (only norms 7 and 14 give moves)', inL and dist == Counter({8: 350, 12: 14700, 14: 37800}),
        f'{dict(sorted(dist.items()))}, {how}, {time.time()-t:.0f}s')
    check('all of them (norms 8, 12, 14) are +-1 vectors and eigenvectors of C (Cr = +-7r)',
          all(set(np.abs(v[v != 0]).tolist()) == {1} and (np.array_equal(C @ v, 7 * v) or np.array_equal(C @ v, -7 * v))
              for v in vecs))
    vecs = [v for v in vecs if int(v @ v) in (7, 14)]
    pm = all(set(np.abs(v[v != 0]).tolist()) == {1} and int((v != 0).sum()) == 14 for v in vecs)
    ev = [1 if np.array_equal(C @ v, 7 * v) else (-1 if np.array_equal(C @ v, -7 * v) else 0) for v in vecs]
    check('each is a +-1 vector on 14 coordinates and an eigenvector of C (Cr = +-7r)', pm and 0 not in ev)
    check('18900 of each eigenvalue', ev.count(1) == 18900 and ev.count(-1) == 18900,
          f'+7: {ev.count(1)}, -7: {ev.count(-1)}')
    exc = set()
    for v, e in zip(vecs, ev):
        W = reflect(C, v)
        exc.add(excess(W))
        if not np.array_equal(W, C - e * np.outer(v, v)):
            exc.add(-1)
    check('every neighbour is C - (+-1) r r^T with excess exactly 84', exc == {84}, f'excesses {sorted(exc)}')
    rng = random.Random(7)
    sample = rng.sample(range(len(vecs)), 200)
    check('7-rank 17 on 200 random neighbours (all of them by D2(c))', all(rank7(reflect(C, vecs[i])) == 17 for i in sample))
    return vecs, ev


# ---------------------------------------------------------------- D2(e)

def part_e(C, vecs, ev, rho):
    print('D2(e). Spinor parity')
    n = 50
    Bm = kernel_lattice(C + 7 * np.eye(n, dtype=np.int64))
    d = gram_det(Bm)
    check('the -7 eigenspace lattice U cap Z^50 of C has rank 25 and determinant 2 * 7^16', len(Bm) == 25 and d == 2 * 7 ** 16,
          f'rank {len(Bm)}, det {d}')
    v7 = 0
    while d % 7 == 0:
        d //= 7
        v7 += 1
    check('its 7-adic valuation equals rank_7 C (Lemma 6.3)', v7 == rho)
    # more symmetric matrices: 7I - sum r_i r_i^T for mutually orthogonal -7 doors r_i
    rng = random.Random(11)
    minus = [v for v, e in zip(vecs, ev) if e == -1]
    M = np.array(minus, dtype=np.int64)
    ok = True
    tested = []
    for trial in range(6):
        fam = []
        cand = list(range(len(M)))
        rng.shuffle(cand)
        target = 3 + 2 * trial
        for i in cand:
            if all(int(M[i] @ M[j]) == 0 for j in fam):
                fam.append(i)
                if len(fam) == target:
                    break
        V = 7 * np.eye(n, dtype=np.int64) - sum(np.outer(M[i], M[i]) for i in fam)
        sym = np.array_equal(V, V.T) and np.array_equal(V @ V, 49 * np.eye(n, dtype=np.int64))
        BU = kernel_lattice(V + 7 * np.eye(n, dtype=np.int64))
        dU = gram_det(BU)
        w = 0
        while dU % 7 == 0:
            dU //= 7
            w += 1
        r7 = rank7(V)
        ok &= sym and len(BU) == len(fam) and w == r7
        tested.append((len(fam), r7))
    check('on 6 symmetric matrices 7I - sum r_i r_i^T (orthogonal doors): V^2 = 49I and v_7(det(U cap Z^50)) = rank_7 V',
          ok, 'dim U, rank_7: ' + ', '.join(f'({a},{b})' for a, b in tested))
    check('C: dim U = 25 and rank_7 = 16 have different parity, so C is not reachable from 7I (Proposition 6.4)',
          (25 - rho) % 2 == 1)


# ---------------------------------------------------------------- D2(f), (g)

def part_f(C, seed=99):
    print('D2(f). The 99-world start')
    V = frey_simplex(C)
    n = 99
    check('V^T V = 49 (I + J) for the simplex of FREY_SEARCH.md Theorem 4.3 (built on Paley(49))',
          np.array_equal(V.T @ V, 49 * (np.eye(n, dtype=np.int64) + 1)))
    hub = (V @ np.ones(n, dtype=np.int64))
    check('its hub is (49, 5, ..., 5), its excess 3724 and its 7-rank 16',
          np.all(hub % 10 == 0) and hub[0] // 10 == 49 and np.all(hub[1:] // 10 == 5) and excess(V) == 3724
          and rank7(V) == 16, f'excess {excess(V)}, rank {rank7(V)}')
    # Lemma 6.1 in the 99-world, on a walk of up-moves from the simplex. At each state: a random sample of the
    # moves found, plus every earlier step vector that is still a move (these are in-code: undoing a step).
    rng = random.Random(seed)
    one = np.ones(n, dtype=np.int64)
    gram_ok = True
    tallies = {'in-code': 0, 'up': 0}
    allok = allcontain = allident = True
    found, hubmoving, ranks, hist = [], [], [], []
    for step in range(6):
        R = pair_moves(V)
        t = (V @ one) // 10
        found.append(len(R))
        hubmoving.append(sum(int(r @ t) != 0 for r in R))
        ranks.append(rank7(V))
        old = [h for h in hist if np.all((V.T @ h) % 7 == 0)]
        rng.shuffle(R)
        for r in R[:6] + old:
            pred, d, contain, ok, ident = code_dynamics_trial(V, r)
            tallies[pred] += 1
            allok &= ok
            allcontain &= contain
            allident &= ident
        hist.append(R[0])
        V = reflect(V, R[0])
        gram_ok &= np.array_equal(V.T @ V, 49 * (np.eye(n, dtype=np.int64) + 1))
    check('a walk of 6 moves from the simplex keeps V^T V = 49 (I + J); the 7-rank goes up by one at each step',
          gram_ok and ranks == list(range(16, 22)), f'ranks {ranks}')
    check('Lemma 6.1 holds in the 99-world on the tested moves (rank change, containment, row-code identity)',
          allok and allcontain and allident, ', '.join(f'{k} {v}' for k, v in tallies.items()))
    info(f'moves found from the LLL basis at the 6 states: {found}; of these, {sum(hubmoving)} move the hub '
         f'(r . t != 0). Both families of WHY_SYMMETRIC.md keep the hub too.')


def theta_counts(n, K):
    th = [0] * (K + 1)
    th[0] = 1
    m = 1
    while m * m <= K:
        th[m * m] += 2
        m += 1
    res = [1] + [0] * K
    for _ in range(n):
        new = [0] * (K + 1)
        for i, a in enumerate(res):
            if a:
                for j, b in enumerate(th):
                    if b and i + j <= K:
                        new[i + j] += a * b
        res = new
    return res


def shape_count(n, k):
    """number of x in Z^n with |x|^2 = k, by summing over multisets of nonzero absolute values"""
    total = 0

    def rec(maxv, rem, parts):
        nonlocal total
        if rem == 0:
            w = len(parts)
            if w > n:
                return
            mult = factorial(n) // factorial(n - w)
            for v in set(parts):
                mult //= factorial(parts.count(v))
            total += mult * 2 ** w
            return
        for v in range(min(maxv, math.isqrt(rem)), 0, -1):
            rec(v, rem - v * v, parts + [v])
    rec(math.isqrt(k), k, [])
    return total


def part_g():
    print('D2(g). How many moves a random code allows')
    for n in (50, 99):
        th = theta_counts(n, 14)
        ok = th[7] == shape_count(n, 7) and th[14] == shape_count(n, 14)
        tot = (th[7] + th[14]) // 2
        check(f'n = {n}: r(7) and r(14) agree by theta series and by shapes', ok, f'r(7) = {th[7]:.4e}, r(14) = {th[14]:.4e}')
        row = ', '.join(f'rho {rho}: {tot / 7 ** rho:.3g}' for rho in range(14, 34, 2))
        info(f'n = {n}: expected number of moves for a random code of dimension rho: {row}')


def main():
    t0 = time.time()
    exact = '--fast' not in sys.argv
    C = paley_conference50()
    rho = part_a(C)
    vecs, ev = part_d(C, exact)
    part_b(C, vecs)
    part_c(C)
    part_e(C, vecs, ev, rho)
    part_f(C)
    part_g()
    print(f'\n{"ALL CHECKS PASS" if not FAILS else "FAILED: " + "; ".join(FAILS)}  ({time.time() - t0:.0f}s)')
    sys.exit(1 if FAILS else 0)


if __name__ == '__main__':
    main()
