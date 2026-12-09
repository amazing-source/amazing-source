"""D11: a start with every hub entry = 3 (mod 10), from a cyclic group of order 11 (DESCENT.md Part 10).

Every check can fail; each line ends in PASS or FAIL and the script exits 1 on any FAIL. INFO lines are
observations.

The certificate is small: a vector v in Z^9 and two columns w_1, w_2 in Z[zeta_11]^9. Everything else is computed.

(a) The quotient. E = 7I - v v^T with v = (0, -1, 0, 1, 1, -3, 1, 1, 0) is an integer matrix with E E^T = 49 I and
    E 1 = 7 1. The block of row sums is D = -E(I + J), with D^T D = 49(I + 11 J) and D 1 = -70 1.
(b) The residue conditions (Lemma 47.2, Theorem 48.1, Lemma 48.2).
    - S = E(I + J) is symmetric mod 11, so S^2 = 49 I mod 11 and U_- = im(S - 7I) is a 2-dimensional subspace of
      F_11^9 on which the form is nondegenerate. Here U_- = span(1, v) mod 11.
    - The residues u_i of the columns w_i (u_i = sum of coefficients mod 11) lie in U_-, are orthogonal, have norm 3,
      and have cost 140, the largest the trace allows. So every entry of w_i is a sum of |u_ij| distinct powers of
      zeta, with one sign.
    - Over all v with |v|^2 = 14 and v.1 = 0, span(1, v) contains an orthogonal pair of light vectors exactly for the
      5040 vectors of the shape (-3, -1, 1, 1, 1, 1, 0, 0, 0) up to order and sign, and for those only one pair.
(c) The lift (Theorem 48.1(b)). W = (w_1 w_2) has W^* W = 14 I_2 in Z[zeta_11]. So X = W W^* - 7I is Hermitian with
    X^2 = 49 I, and X = D (mod 1 - zeta) entry by entry.
(d) The start (Lemma 47.1). The fibre product Z[C_11] = Z x_{F_11} Z[zeta_11] glues D and X into a 9 x 9 matrix
    over Z[C_11], that is, a 99 x 99 integer matrix V with circulant 11 x 11 blocks.
    - V^T V = 49(I + J), V = V^T, V 1 = -70 1. So the hub is t = -7 1: every entry is = 3 (mod 10), the hub classes are
      (n1, n3, n5) = (0, 99, 0), as for a graph, and -V has hub 7 1 exactly.
    - Entries in {-5, -4, -2, -1, 0, 1}; excess 2596; 7-rank 21.
(e) Proposition 43.3, form (c). P = 10(0 + (-V)) - 7J is symmetric with P^2 = 4900 I, P = 3J (mod 10), and its first
    row and column are -7 1. It is not a graph: it has entries other than 3, -7, -17.
(f) Lemma 43.1. The cyclic shift inside the nine orbits is an unsigned symmetry of V; it fixes no coordinate and
    exactly one vertex (the origin), so the coordinates form 9 orbits and the vertices 10.
(g) Optional (--search): CP-SAT reproduces a lift of the two residue vectors from scratch (needs ortools).
(h) Proposition 48.4: one reflection is never enough. No integer E with E E^T = 49 I has S = E(I + J) mod 11 equal to
    +-7I, or to +-(7I - c u u^T) with u light. After the reduction in the proof (u has no zero entry, norm 3, c = 1)
    the search runs over all such u of cost at most 140, up to sign.

Usage: python3 -I descent_start11.py                  (about 15 s)
       python3 -I descent_start11.py --search         (also re-runs the CP-SAT lift)
       python3 -I descent_start11.py --write PATH     (writes V as 99 lines of 99 integers)
       python3 -I descent_start11.py lifts N SECONDS [--write PATH]
           enumerates up to N lifts (w_1, w_2) of (u_1, u_2) with CP-SAT (one worker, so the run is reproducible),
           rebuilds and verifies each start, and prints the excess and 7-rank of the distinct ones; --write saves one
           of least excess (DESCENT.md §50; needs ortools)
       python3 -I descent_start11.py walk SEED N [PATH]
           the reflection walk of DESCENT.md §44 from V (or from the matrix in PATH) for N steps (DESCENT.md §50)
"""
import itertools
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import descent_calibration as D  # noqa: E402
from descent_calibration import check, info  # noqa: E402

I9 = np.eye(9, dtype=np.int64)
J9 = np.ones((9, 9), dtype=np.int64)
V_VEC = (0, -1, 0, 1, 1, -3, 1, 1, 0)
# column i, row j: (sign, exponents) meaning sign * sum_{t in exponents} zeta^t
W_DATA = [
    [(1, (0, 1, 2, 8, 9)), (0, ()), (1, (0, 2, 5, 6, 10)), (-1, (0,)), (-1, (0,)), (1, (0,)), (-1, (0,)), (-1, (0,)),
     (1, (0, 1, 3, 5, 9))],
    [(1, (0,)), (1, (0, 3, 4, 10)), (1, (3,)), (-1, (6, 8)), (-1, (7, 10)), (-1, (7,)), (-1, (1, 6)), (-1, (5, 7)),
     (1, (5,))],
]
BAL = [0, 1, 2, 3, 4, 5, -5, -4, -3, -2, -1]
MINT = [abs(b) * (11 - abs(b)) for b in BAL]


# ---------------------------------------------------------------- Z[C_11] and Z[zeta_11]

def gr(sign, exps):
    a = np.zeros(11, dtype=np.int64)
    for t in exps:
        a[t] += sign
    return a


def mul(a, b):
    """product in Z[C_11] (cyclic convolution)"""
    c = np.zeros(11, dtype=np.int64)
    for t in range(11):
        if a[t]:
            c += a[t] * np.roll(b, t)
    return c


def bar(a):
    """g -> g^{-1}"""
    return np.roll(a[::-1], 1)


def as_integer(c):
    """the value of c in Z[zeta_11] if it is a rational integer, else None (1 + zeta + ... + zeta^10 = 0)"""
    return int(c[0] - c[1]) if np.all(c[1:] == c[1]) else None


def zero_in_zeta(c):
    return bool(np.all(c == c[0]))


def W_columns():
    return [[gr(s, e) for s, e in col] for col in W_DATA]


# ---------------------------------------------------------------- mod 11 linear algebra

def rref11(A):
    A = np.array(A, dtype=np.int64) % 11
    r = 0
    for c in range(A.shape[1]):
        piv = [i for i in range(r, A.shape[0]) if A[i, c]]
        if not piv:
            continue
        A[[r, piv[0]]] = A[[piv[0], r]]
        A[r] = A[r] * pow(int(A[r, c]), 9, 11) % 11
        for i in range(A.shape[0]):
            if i != r and A[i, c]:
                A[i] = (A[i] - A[i, c] * A[r]) % 11
        r += 1
    return A[:r]


def span11(rows):
    return rref11(np.array(rows, dtype=np.int64))


def same_span(A, B):
    a, b = span11(A), span11(B)
    return a.shape == b.shape and np.array_equal(a, b)


def light(u):
    u = [int(x) % 11 for x in u]
    n = sum(x * x for x in u) % 11
    c = sum(MINT[x] for x in u)
    return (n == 3 and c <= 140) or (n == 7 and c <= 70)


# ---------------------------------------------------------------- parts

def part_a():
    v = np.array(V_VEC, dtype=np.int64)
    E = 7 * I9 - np.outer(v, v)
    Dm = -E @ (I9 + J9)
    check('D11(a) E = 7I - v v^T is an integer matrix with E E^T = 49 I and E 1 = 7 1',
          np.array_equal(E @ E.T, 49 * I9) and np.array_equal(E.sum(1), 7 * np.ones(9, dtype=np.int64)),
          f'v = {V_VEC}, |v|^2 = {int(v @ v)}, v.1 = {int(v.sum())}')
    check('D11(a) D = -E(I + J) has D^T D = 49(I + 11 J) and D 1 = -70 1',
          np.array_equal(Dm.T @ Dm, 49 * (I9 + 11 * J9)) and np.all(Dm.sum(1) == -70))
    return v, E, Dm


def part_b(v, E):
    S = (E @ (I9 + J9)) % 11
    sym = np.array_equal(S, S.T)
    check('D11(b) S = E(I + J) is symmetric mod 11 and S^2 = 49 I (mod 11)', sym and np.array_equal(S @ S % 11, 5 * I9))
    Um = span11(((S - 7 * I9) % 11).T)
    Up = span11(((S + 7 * I9) % 11).T)
    check('D11(b) U_- = im(S - 7I) = span(1, v) mod 11 has dimension 2, U_+ = im(S + 7I) has dimension 7',
          Um.shape[0] == 2 and Up.shape[0] == 7 and same_span(Um, [np.ones(9, dtype=np.int64), v % 11]))
    Wc = W_columns()
    U = [np.array([int(e.sum()) % 11 for e in col], dtype=np.int64) for col in Wc]
    G = np.array([[int(a @ b) % 11 for b in U] for a in U])
    costs = [sum(MINT[x] for x in u) for u in U]
    minimal = all(len(set(np.sign(e[e != 0]).tolist())) <= 1 and int(np.abs(e).sum()) == abs(BAL[int(e.sum()) % 11])
                  and np.all(np.abs(e) <= 1) for col in Wc for e in col)
    check('D11(b) the residues u_i of w_i lie in U_-, are orthogonal with norm 3, and have cost 140 (every entry is a '
          'signed sum of |u_ij| distinct powers of zeta)',
          same_span(np.vstack([Um, U]), Um) and np.array_equal(G, 3 * np.eye(2, dtype=np.int64)) and costs == [140, 140]
          and minimal, f'u_1 = {tuple(U[0].tolist())}, u_2 = {tuple(U[1].tolist())}')
    return U


def scan_rank_one():
    """all v with |v|^2 = 14, v.1 = 0; for which does span(1, v) mod 11 contain an orthogonal pair of light vectors?"""
    out = []

    def rec(pref, left):
        if len(pref) == 9:
            if left == 0 and sum(pref) == 0:
                out.append(tuple(pref))
            return
        for x in range(-3, 4):
            if x * x <= left:
                rec(pref + [x], left - x * x)
    rec([], 14)
    good = {}
    one = np.ones(9, dtype=np.int64)
    for v in out:
        va = np.array(v, dtype=np.int64)
        vecs = []
        for a in range(11):
            for b in range(11):
                if (a, b) == (0, 0):
                    continue
                u = (a * one + b * va) % 11
                fn = u[np.nonzero(u)[0][0]]
                if fn <= 5 and light(u):
                    vecs.append(u)
        pairs = [(x, y) for x, y in itertools.combinations(vecs, 2) if int(x @ y) % 11 == 0]
        if pairs:
            good[v] = pairs
    return out, good


def part_b_scan():
    allv, good = scan_rank_one()
    shapes = {tuple(sorted(v)) for v in good} | {tuple(sorted(-x for x in v)) for v in good}
    target = {(-3, -1, 0, 0, 0, 1, 1, 1, 1), (-1, -1, -1, -1, 0, 0, 0, 1, 3)}
    check('D11(b) over all v with |v|^2 = 14 and v.1 = 0, span(1, v) mod 11 has an orthogonal light pair exactly for the '
          '5040 vectors of shape (-3, -1, 1, 1, 1, 1, 0, 0, 0) up to order and sign, each with one pair',
          len(good) == 5040 and shapes == target and all(len(p) == 1 for p in good.values()),
          f'{len(allv)} vectors v, {len(good)} with a pair')


def part_c(Dm):
    Wc = W_columns()
    gram = gram_W(Wc)
    check('D11(c) W^* W = 14 I_2 in Z[zeta_11]', gram == [[14, 0], [0, 14]], f'Gram {gram}')
    X = X_from_W(Wc)
    herm = all(np.array_equal(X[a, b], bar(X[b, a])) for a in range(9) for b in range(9))
    sq = all((as_integer(sum(mul(X[a, c], X[c, b]) for c in range(9))) == (49 if a == b else 0)) or
             (a != b and zero_in_zeta(sum(mul(X[a, c], X[c, b]) for c in range(9))))
             for a in range(9) for b in range(9))
    cong = all((int(X[a, b].sum()) - int(Dm[a, b])) % 11 == 0 for a in range(9) for b in range(9))
    check('D11(c) X = W W^* - 7I is Hermitian, X^2 = 49 I in Z[zeta_11], and X = D (mod 1 - zeta) entrywise',
          herm and sq and cong)
    return X


def build_V(X, Dm):
    Vg = np.zeros_like(X)
    for a in range(9):
        for b in range(9):
            d = int(Dm[a, b]) - int(X[a, b].sum())
            Vg[a, b] = X[a, b] + d // 11
    V = np.zeros((99, 99), dtype=np.int64)
    for a in range(9):
        for b in range(9):
            for x in range(11):
                V[11 * a + x, 11 * b:11 * b + 11] = np.roll(Vg[a, b], x)
    return V


def part_d(X, Dm):
    V = build_V(X, Dm)
    one = np.ones(99, dtype=np.int64)
    ok = np.array_equal(V.T @ V, 49 * (np.eye(99, dtype=np.int64) + 1))
    t = V.sum(1) // 10
    check('D11(d) V is an integer simplex: V^T V = 49(I + J); V = V^T', ok and np.array_equal(V, V.T))
    check('D11(d) V 1 = -70 1: the hub is t = -7 1, every entry = 3 (mod 10), hub classes (n1, n3, n5) = (0, 99, 0)',
          np.array_equal(V @ one, -70 * one) and np.all(t % 10 == 3))
    vals = sorted(set(V.flatten().tolist()))
    ex, r7 = D.excess(V), D.rank7(V)
    check('D11(d) entries, excess and 7-rank', vals == [-5, -4, -2, -1, 0, 1] and ex == 2596 and r7 == 21,
          f'entries {vals}, excess {ex}, 7-rank {r7}, diagonal {sorted(set(np.diag(V).tolist()))}')
    info('excess: V0 3724 (frozen row), V1 2982 (hub classes (0, 49, 50)), this start 2596 (hub classes (0, 99, 0)); '
         'a graph has 0')
    return V


def part_e(V):
    S1 = -V
    P = np.zeros((100, 100), dtype=np.int64)
    P[1:, 1:] = 10 * S1
    P -= 7
    ok = np.array_equal(P @ P, 4900 * np.eye(100, dtype=np.int64)) and np.array_equal(P, P.T)
    check('D11(e) P = 10(0 + (-V)) - 7J is symmetric with P^2 = 4900 I, P = 3J (mod 10), first row and column -7 1',
          ok and np.all(P % 10 == 3) and np.all(P[:, 0] == -7) and np.all(P[0] == -7))
    vals = sorted(set(P[1:, 1:].flatten().tolist()))
    check('D11(e) the simplex is not a graph: P has entries other than 3, -7, -17', not set(vals) <= {3, -7, -17},
          f'entries of the lower block {vals}')


def part_f(V):
    perm = np.array([11 * (i // 11) + (i % 11 + 1) % 11 for i in range(99)])
    Pg = np.zeros((99, 99), dtype=np.int64)
    Pg[perm, np.arange(99)] = 1
    sym = np.array_equal(Pg @ V @ Pg.T, V)
    fixed_coords = int(np.sum(perm == np.arange(99)))
    # vertices: the origin and the 99 columns; phi(x) = Pg x permutes them; count fixed vertices
    cols = {tuple(V[:, a].tolist()): a for a in range(99)}
    img = [cols.get(tuple((Pg @ V[:, a]).tolist())) for a in range(99)]
    fixed_vertices = 1 + sum(1 for a in range(99) if img[a] == a)
    check('D11(f) Lemma 43.1: the shift inside the nine orbits is an unsigned symmetry; it fixes 0 coordinates and '
          'exactly 1 vertex (9 coordinate orbits, 10 vertex orbits)',
          sym and None not in img and fixed_coords == 0 and fixed_vertices == 1)


def lift_model(phase_break):
    """CP-SAT model for lifts of (u_1, u_2): BoolVars for the exponent sets, |w_i|^2 = 14 and w_1^* w_2 = 0 as
    autocorrelation and cross-correlation equations (Lemma 48.2: both residues are tight)"""
    from ortools.sat.python import cp_model
    U = [[int(gr(s, e).sum()) % 11 for s, e in col] for col in W_DATA]
    m = cp_model.CpModel()
    A = []
    for i in range(2):
        col = []
        for j in range(9):
            r = BAL[U[i][j]]
            if r == 0:
                col.append(None)
                continue
            bs = [m.NewBoolVar('') for _ in range(11)]
            m.Add(sum(bs) == abs(r))
            col.append((1 if r > 0 else -1, bs))
        A.append(col)

    def prod(x, y):
        z = m.NewBoolVar('')
        if x is y:
            m.Add(z == x)
        else:
            m.AddMultiplicationEquality(z, [x, y])
        return z
    for i in range(2):
        K = sum(abs(BAL[x]) for x in U[i])
        for s in range(1, 6):
            m.Add(sum(prod(A[i][j][1][t], A[i][j][1][(t + s) % 11]) for j in range(9) if A[i][j]
                      for t in range(11)) == K - 14)
    mu = m.NewIntVar(-200, 200, '')
    for s in range(11):
        m.Add(sum(A[0][j][0] * A[1][j][0] * prod(A[0][j][1][t], A[1][j][1][(t + s) % 11])
                  for j in range(9) if A[0][j] and A[1][j] for t in range(11)) == mu)
    if phase_break:
        # the row phase zeta^a (a relabelling inside orbit j): the first nonzero entry of row j contains exponent 0
        for j in range(9):
            for i in range(2):
                if A[i][j]:
                    m.Add(A[i][j][1][0] == 1)
                    break
    return m, A


def W_from_solution(A, value):
    return [[(np.array([A[i][j][0] * value(b) for b in A[i][j][1]], dtype=np.int64) if A[i][j]
              else np.zeros(11, dtype=np.int64)) for j in range(9)] for i in range(2)]


def gram_W(Wc):
    return [[as_integer(sum(mul(bar(Wc[i][j]), Wc[l][j]) for j in range(9))) for l in range(2)] for i in range(2)]


def X_from_W(Wc):
    X = np.zeros((9, 9, 11), dtype=np.int64)
    for a in range(9):
        for b in range(9):
            X[a, b] = mul(Wc[0][a], bar(Wc[0][b])) + mul(Wc[1][a], bar(Wc[1][b]))
        X[a, a, 0] -= 7
    return X


def part_g():
    try:
        from ortools.sat.python import cp_model
    except ImportError:
        info('D11(g) skipped: ortools not installed')
        return
    m, A = lift_model(False)
    sv = cp_model.CpSolver()
    sv.parameters.max_time_in_seconds = 120
    sv.parameters.num_workers = 4
    t0 = time.time()
    st = sv.Solve(m)
    ok = st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
    gram = gram_W(W_from_solution(A, sv.Value)) if ok else None
    check('D11(g) CP-SAT finds a lift of (u_1, u_2) from scratch with W^* W = 14 I_2', ok and gram == [[14, 0], [0, 14]],
          f'{sv.StatusName(st)} in {time.time() - t0:.1f}s')


def part_h():
    """Proposition 48.4: S = E(I + J) mod 11 is never +-7I or +-(7I - c u u^T) with u light"""
    MINSQ = np.array([min(r * r, (11 - r) ** 2) for r in range(11)])
    SQ = np.array([(r * r) % 11 for r in range(11)])
    MT = np.array(MINT)
    # k = 0: E = +-7(I + J) mod 11; one row: 14 = 3 on the diagonal, 7 elsewhere
    k0 = int(MINSQ[14 % 11] + 8 * MINSQ[7])
    # k = 1, a zero entry u_i: row i is 7 e_i + 7 1 again
    nz = np.arange(1, 11)

    def table(n):
        T = np.array(list(itertools.product(nz, repeat=n)), dtype=np.int64)
        return T, MT[T].sum(1), SQ[T].sum(1) % 11
    A4, ca, na = table(4)
    B5, cb, nb = table(5)
    o = np.argsort(cb, kind='stable')
    B5, cb, nb = B5[o], cb[o], nb[o]
    tested = surv = 0
    diag = np.arange(9)
    for i in range(len(A4)):
        if A4[i, 0] > 5:
            continue                                  # one of each +-pair
        m = np.searchsorted(cb, 140 - ca[i], side='right')
        sel = np.nonzero((na[i] + nb[:m]) % 11 == 3)[0]
        if not len(sel):
            continue
        U = np.empty((len(sel), 9), dtype=np.int64)
        U[:, :4] = A4[i]
        U[:, 4:] = B5[sel]
        sig = U.sum(1) % 11
        M = (7 - U[:, :, None] * (U[:, None, :] + sig[:, None, None])) % 11      # (7I - u u^T)(I + J), c = 1
        M[:, diag, diag] = (M[:, diag, diag] + 7) % 11
        tested += len(U)
        surv += int((MINSQ[M].sum(2) <= 49).all(1).sum())
    check('D11(h) Proposition 48.4: k = 0 and k = 1 are impossible (a row of E would need a sum of squares > 49)',
          k0 > 49 and tested == 769536 and surv == 0,
          f'k = 0: row cost {k0}; k = 1: {tested} vectors u (no zero entry, norm 3, cost <= 140, up to sign), '
          f'{surv} with every row liftable')


def lifts(nmax, seconds):
    from ortools.sat.python import cp_model
    import collections
    m, A = lift_model(True)

    class CB(cp_model.CpSolverSolutionCallback):
        def __init__(self):
            super().__init__()
            self.sols = []

        def on_solution_callback(self):
            self.sols.append(W_from_solution(A, self.Value))
            if len(self.sols) >= nmax:
                self.StopSearch()
    sv = cp_model.CpSolver()
    sv.parameters.enumerate_all_solutions = True
    sv.parameters.num_workers = 1
    sv.parameters.max_time_in_seconds = seconds
    cb = CB()
    t0 = time.time()
    st = sv.Solve(m, cb)
    print(f'CP-SAT {sv.StatusName(st)}: {len(cb.sols)} lifts in {time.time() - t0:.0f}s')
    v = np.array(V_VEC, dtype=np.int64)
    Dm = -(7 * I9 - np.outer(v, v)) @ (I9 + J9)
    seen, stats, best = set(), collections.Counter(), None
    one = np.ones(99, dtype=np.int64)
    for Wc in cb.sols:
        if gram_W(Wc) != [[14, 0], [0, 14]]:
            check('lift has W^* W = 14 I_2', False)
            continue
        V = build_V(X_from_W(Wc), Dm)
        key = V.tobytes()
        if key in seen:
            continue
        seen.add(key)
        ok = (np.array_equal(V.T @ V, 49 * (np.eye(99, dtype=np.int64) + 1)) and np.array_equal(V, V.T)
              and np.array_equal(V @ one, -70 * one))
        if not ok:
            check('lift gives a symmetric simplex with V 1 = -70 1', False)
            continue
        ex = D.excess(V)
        stats[(ex, D.rank7(V), min(int(V.min()), 0), int(V.max()))] += 1
        if best is None or ex < best[0]:
            best = (ex, V)
    check(f'every lift gives a symmetric simplex with hub -7 1 ({len(seen)} distinct V from {len(cb.sols)} lifts)',
          len(seen) > 0)
    for (ex, r7, lo, hi), c in sorted(stats.items()):
        print(f'  excess {ex}  7-rank {r7}  entries in [{lo}, {hi}]  : {c}')
    return best


def walk_main():
    import descent_unfrozen as U
    seed, n = int(sys.argv[2]), int(sys.argv[3])
    if len(sys.argv) > 4:
        V = np.array([[int(x) for x in line.split()] for line in open(sys.argv[4]) if not line.startswith('#')],
                     dtype=np.int64)
    else:
        v, E, Dm = part_a()
        V = build_V(part_c(Dm), Dm)
    if not U.is_simplex(V):
        print('not a simplex')
        sys.exit(1)
    rows, h0 = U.walk(V, n, np.random.default_rng(seed), verbose=True)
    print(f'hub classes {h0} throughout: {all(r[3] == h0 for r in rows)}; excess {rows[0][1]} -> '
          f'{min(r[1] for r in rows)}; 7-rank {rows[0][2]} -> {rows[-1][2]}')
    sys.exit(0 if all(r[3] == h0 and r[5] and r[7] for r in rows) else 1)


def write_V(V, path):
    with open(path, 'w') as f:
        f.write('# 99 x 99 integer matrix V with V^T V = 49(I + J), V = V^T, V 1 = -70 1 (DESCENT.md Part 10, D11)\n')
        for row in V.tolist():
            f.write(' '.join(str(x) for x in row) + '\n')
    info(f'wrote V to {path}')


def main():
    if len(sys.argv) > 1 and sys.argv[1] == 'walk':
        walk_main()
    t0 = time.time()
    if len(sys.argv) > 1 and sys.argv[1] == 'lifts':
        print('D11 lifts: lifts of (u_1, u_2) and the starts they give (DESCENT.md §50)')
        best = lifts(int(sys.argv[2]), float(sys.argv[3]))
        if best is not None and '--write' in sys.argv:
            write_V(best[1], sys.argv[sys.argv.index('--write') + 1])
    else:
        print('D11: a start with hub -7 1 from a cyclic group of order 11 (DESCENT.md Part 10)')
        v, E, Dm = part_a()
        part_b(v, E)
        part_b_scan()
        X = part_c(Dm)
        V = part_d(X, Dm)
        part_e(V)
        part_f(V)
        part_h()
        if '--search' in sys.argv:
            part_g()
        if '--write' in sys.argv:
            write_V(V, sys.argv[sys.argv.index('--write') + 1])
    print(('ALL CHECKS PASS' if not D.FAILS else f'{len(D.FAILS)} CHECKS FAILED') + f'  ({time.time() - t0:.0f}s)')
    sys.exit(1 if D.FAILS else 0)


if __name__ == '__main__':
    main()
