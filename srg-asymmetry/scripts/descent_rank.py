"""D13: no simplex has 7-rank 2 or 3 (DESCENT.md Part 12).

Every check can fail; each line ends in PASS or FAIL and the script exits 1 on any FAIL. INFO lines are
observations.

Notation (DESCENT.md §59). For a simplex V with hub t = V1/10, put x_{i0} = t_i and x_{ij} = t_i - 10 V_ij: the
coordinates of 10 f_i, where f_i = 7 e_i is the i-th frame vector in the coordinates of A_99^[10] (vertices
0, 1, ..., 99). Rows i, i' are in one row class when rows i, i' of V are equal mod 7 up to sign; vertices a, b are in
one vertex class when columns a, b of V are equal mod 7 (vertex 0 is the zero column).

(a) The class structure (Lemma 59.1) on the simplices at hand: V_0 of FREY_SEARCH.md Theorem 4.3, the three starts of
    Parts 10 and 11, and the last simplex of each recorded walk of Part 11.
    - The row classes of size >= 2 and the vertex classes of size >= 2 have the same sizes, and there is one more
      vertex class of size 1 than row classes of size 1.
    - Two rows of a class (after the sign) differ in exactly two columns, by 7 and -7.
    - Each row class R of size >= 2 satisfies the row equations: with class values X_R(C) and the value x_m on its
      matched vertex class, sum_C |C| X_R(C)^2 = 140 |x_m| and sum_C |C| X_R(C) = 70 sign(x_m).
(b) The row equations, solved (Lemma 59.2): all distributions of class values of a row class of size >= 2, for the
    types k = 1, 3, 5 (x = k mod 10; 7 and 9 are 3 and 1 after negating the row). There are 192, 14 and 2. The matched
    vertex class has at most 6 vertices. Residues mod 7: type 1 puts at least 73 vertices on residue 1; type 3 at
    least 65 on residue 3 and 25 on residue 0; type 5 exactly 49 on each of residues 2 and 5.
(c) Two row classes of size >= 2 with independent points (Theorem 60.1): for every pair of types the residue sets of
    (b) meet in at most 4 vertex classes carrying at least 96 vertices, so one vertex class has at least 24 > 6
    vertices.
(d) The count: at most 3 row classes of size >= 2 (one direction of F_7^2), at most 24 row classes in all, hence at
    most 3 * 6 + 21 = 39 < 99 rows.
(e) Optional (--search, needs ortools, about a minute): CP-SAT confirms independently that the class-level equations
    of a 7-rank-2 simplex have no solution with 4 classes whose off-diagonal values lie in [-3, 3].
(f) Every row (Lemma 59.3): its values x (= k mod 10) satisfy sum x^2 = 4900 and sum x = 0. An exact LP (vertex
    enumeration in rational arithmetic) shows that at least 80 vertices have residue 1 or 5 mod 7 for type 1, at least
    86 have residue 0 or 3 for type 3, and at least 88 have residue 2 or 5 for type 5. Checked on every row of the
    simplices of (a) and of every simplex along the walks of Part 11.
(g) Rank 3 (Theorem 60.2): two row classes of type 1 and size >= 2 with independent points would force a vertex class of
    ceil(46 / 7) = 7 > 6 vertices, so at most 3 vertex classes have 3 or more vertices. Three rows with independent
    points put at least 40 vertices on 8 points, which carry at most 3 * 6 + 5 * 2 = 28.

Usage: python3 -I descent_rank.py           (about 30 s)
       python3 -I descent_rank.py --search  (adds (e))

Needs numpy and python-flint (and fpylll for the walks of Part 11).
"""
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import descent_calibration as D  # noqa: E402
import descent_cone11 as C11  # noqa: E402

FAILS = []


def check(label, ok, extra=''):
    print(f'  [{"PASS" if ok else "FAIL"}] {label}{(": " + extra) if extra else ""}', flush=True)
    if not ok:
        FAILS.append(label)


def info(s):
    print(f'  [INFO] {s}', flush=True)


# ---------------------------------------------------------------- (a) the class structure

def row_classes(V):
    keys = {}
    for i, row in enumerate(V % 7):
        w = tuple(int(a) for a in row)
        k = min(w, tuple((-a) % 7 for a in w))
        keys.setdefault(k, []).append(i)
    return list(keys.values())


def vertex_classes(V):
    keys = {}
    cols = [np.zeros(V.shape[0], dtype=np.int64)] + [V[:, j] % 7 for j in range(V.shape[1])]
    for a, c in enumerate(cols):
        keys.setdefault(tuple(int(x) for x in c), []).append(a)
    return list(keys.values())


def class_structure(V):
    """returns (sizes match, rows differ by +-7 at two columns, row equations hold, number of row classes >= 2)"""
    t = V.sum(1) // 10
    X = np.hstack([t[:, None], t[:, None] - 10 * V])
    rows, verts = row_classes(V), vertex_classes(V)
    rs = sorted(len(r) for r in rows if len(r) > 1)
    vs = sorted(len(c) for c in verts if len(c) > 1)
    sizes = rs == vs and sum(len(r) == 1 for r in rows) == sum(len(c) == 1 for c in verts) - 1
    diff_ok, eq_ok = True, True
    for R in rows:
        if len(R) < 2:
            continue
        base = V[R[0]]
        for i in R[1:]:
            s = 1 if np.all((V[i] - base) % 7 == 0) else -1
            d = s * V[i] - base
            nz = np.flatnonzero(d)
            diff_ok &= len(nz) == 2 and sorted(d[nz].tolist()) == [-7, 7]
        x = X[R[0]]
        fixed, special = [], None
        for c in verts:
            u = np.unique(x[c])
            if len(u) == 1:
                fixed.append((int(u[0]), len(c)))
            else:
                special = (sorted(int(v) for v in x[c]), len(c))
        if special is None:
            eq_ok = False
            continue
        vals, n = special
        good = False
        for xm in set(vals):
            if xm == 0 or vals.count(xm) != n - 1 or (xm - 70 * int(np.sign(xm))) not in vals:
                continue
            s2 = sum(c * v * v for v, c in fixed) + n * xm * xm
            s1 = sum(c * v for v, c in fixed) + n * xm
            good |= s2 == 140 * abs(xm) and s1 == 70 * int(np.sign(xm))
        eq_ok &= good
    return sizes, diff_ok, eq_ok, len(rs)


# ---------------------------------------------------------------- (b) the row equations

def row_distributions(k, xm, maxval=99):
    """count vectors n_x over x = k (mod 10): sum n = 100, sum n x^2 = 140|x_m|, sum n x = 70 sign(x_m), n_{x_m} >= 2"""
    vals = sorted((x for x in range(-maxval, maxval + 1) if x % 10 == k % 10), key=lambda x: x * x)
    S2, S1 = 140 * abs(xm), 70 * (1 if xm > 0 else -1)
    out = []

    def rec(i, left, s2, s1, cur):
        if left == 0:
            if s2 == 0 and s1 == 0 and cur.get(xm, 0) >= 2:
                out.append(dict(cur))
            return
        if i == len(vals) or s2 < left * vals[i] ** 2:
            return
        x = vals[i]
        for c in range(min(left, s2 // (x * x)), -1, -1):
            if c:
                cur[x] = c
            else:
                cur.pop(x, None)
            rec(i + 1, left - c, s2 - c * x * x, s1 - c * x, cur)
        cur.pop(x, None)

    rec(0, 100, S2, S1, {})
    return out


def lp_bulk(k, S, maxv=70):
    """exact LP minimum of #vertices with residue in S, over n_x >= 0 with sum n = 100, sum n x^2 = 4900, sum n x = 0
    (x = k mod 10): the optimum is at a vertex with at most 3 nonzero n_x"""
    from fractions import Fraction
    from itertools import combinations
    vals = [x for x in range(-maxv, maxv + 1) if x % 10 == k % 10]
    best = None
    for size in (1, 2, 3):
        for T in combinations(vals, size):
            A = [[Fraction(c) for c in row] for row in ([1] * size, [x * x for x in T], list(T))]
            b = [Fraction(100), Fraction(4900), Fraction(0)]
            M = [A[i] + [b[i]] for i in range(3)]
            r, ok = 0, True
            for c in range(size):
                piv = next((i for i in range(r, 3) if M[i][c] != 0), None)
                if piv is None:
                    ok = False
                    break
                M[r], M[piv] = M[piv], M[r]
                for i in range(3):
                    if i != r and M[i][c] != 0:
                        f = M[i][c] / M[r][c]
                        M[i] = [a - f * bb for a, bb in zip(M[i], M[r])]
                r += 1
            if not ok or any(M[i][size] != 0 for i in range(r, 3)):
                continue
            sol = [M[i][size] / M[i][i] for i in range(size)]
            if any(v < 0 for v in sol):
                continue
            obj = sum(v for x, v in zip(T, sol) if x % 7 in S)
            best = obj if best is None or obj < best else best
    return best


def main():
    t0 = time.time()
    print('D13: no simplex of 7-rank 2 or 3 (DESCENT.md Part 12)')

    # (a)
    sims = [('V_0 of FREY_SEARCH.md Theorem 4.3', D.frey_simplex(D.paley_conference50()))]
    S = C11.starts()
    sims += [(f'the start {k}', V) for k, V in S.items()]
    for w in C11.read_walks():
        V = S[w['start']]
        for kind, ex, rk, rho in w['steps']:
            V = D.reflect(V, rho)
        sims.append((f'the end of walk {w["name"]}', V))
    allok = [True, True, True]
    for name, V in sims:
        res = class_structure(V)
        for j in range(3):
            allok[j] &= res[j]
        info(f'{name}: 7-rank {D.rank7(V)}, {res[3]} row classes of size >= 2')
    check(f'D13(a) on {len(sims)} simplices: the row classes and vertex classes of size >= 2 have the same sizes, '
          'with one more vertex class of size 1 (Lemma 59.1)', allok[0])
    check('D13(a) two rows of a class differ in exactly two columns, by 7 and -7 (Lemma 59.1)', allok[1])
    check('D13(a) every row class of size >= 2 satisfies sum |C| X^2 = 140 |x_m| and sum |C| X = 70 sign(x_m)',
          allok[2])
    V0 = sims[0][1]
    check('D13(a) V_0 has 49 row classes of size 2 (rows j and j + 49), of type 5 with x_m = +-35',
          class_structure(V0)[3] == 49 and sorted(len(r) for r in row_classes(V0) if len(r) > 1) == [2] * 49)

    # (b)
    bulk = {}
    counts, maxsize = {}, {}
    for k in (1, 3, 5):
        sols = []
        for xm in range(-70, 71):
            if xm % 10 == k % 10 and xm:
                sols += [(xm, s) for s in row_distributions(k, xm)]
        counts[k] = len(sols)
        maxsize[k] = max(s[xm] for xm, s in sols)
        res = {r: min(sum(c for x, c in s.items() if x % 7 == r) for xm, s in sols) for r in range(7)}
        bulk[k] = res
    check('D13(b) the row equations have 192, 14 and 2 solutions for the types 1, 3, 5 (Lemma 59.2)',
          (counts[1], counts[3], counts[5]) == (192, 14, 2), str(counts))
    check('D13(b) a row class of size >= 2 has at most 6 rows (type 1 only; types 3 and 5: exactly 2)',
          (maxsize[1], maxsize[3], maxsize[5]) == (6, 2, 2), str(maxsize))
    check('D13(b) residues: type 1 has >= 73 vertices on residue 1; type 3 >= 65 on 3 and >= 25 on 0; '
          'type 5 has 49 on 2 and 49 on 5',
          bulk[1][1] >= 73 and bulk[3][3] >= 65 and bulk[3][0] >= 25 and bulk[5][2] >= 49 and bulk[5][5] >= 49,
          str({k: {r: v for r, v in bulk[k].items() if v} for k in bulk}))

    # (c) residue sets: (residues, guaranteed vertices)
    opts = {1: [({1}, bulk[1][1])],
            3: [({3}, bulk[3][3]), ({0}, bulk[3][0]), ({3, 0}, bulk[3][3] + bulk[3][0])],
            5: [({2}, bulk[5][2]), ({5}, bulk[5][5]), ({2, 5}, bulk[5][2] + bulk[5][5])]}
    worst = 10 ** 9
    table = {}
    for k in (1, 3, 5):
        for kk in (1, 3, 5):
            best = 0
            for s1, c1 in opts[k]:
                for s2, c2 in opts[kk]:
                    pts = len(s1) * len(s2)           # residue lines in two directions meet in len(s1) * len(s2) points
                    best = max(best, math.ceil((c1 + c2 - 100) / pts))
            table[(k, kk)] = best
            worst = min(worst, best)
    check('D13(c) two row classes of size >= 2 with independent points force a vertex class of >= 24 vertices '
          '(Theorem 60.1)', worst >= 24 and worst > max(maxsize.values()), str(table))

    # (d)
    rows_max = 3 * max(maxsize.values()) + (24 - 3)
    check('D13(d) so the row classes of size >= 2 share one direction: at most 3 of them, and at most '
          f'3 * 6 + 21 = {rows_max} < 99 rows (Theorem 60.1)', rows_max < 99)

    # (f)
    BULK = {1: ({1, 5}, 80), 3: ({0, 3}, 86), 5: ({2, 5}, 88)}
    lp = {k: lp_bulk(k, S_) for k, (S_, c) in BULK.items()}
    check('D13(f) every row puts >= 80 vertices on residues {1, 5} (type 1), >= 86 on {0, 3} (type 3), '
          '>= 88 on {2, 5} (type 5): exact LP (Lemma 59.3)', all(lp[k] >= BULK[k][1] for k in BULK),
          str({k: str(v) for k, v in lp.items()}))
    least, nrows = {1: 10 ** 9, 3: 10 ** 9, 5: 10 ** 9}, 0
    walk_sims = list(sims)
    for w in C11.read_walks():
        V = S[w['start']]
        for kind, ex, rk, rho in w['steps']:
            V = D.reflect(V, rho)
            walk_sims.append((w['name'], V.copy()))
    for name, V in walk_sims:
        t = V.sum(1) // 10
        for x in np.hstack([t[:, None], t[:, None] - 10 * V]):
            k = int(x[0]) % 10
            if k in (7, 9):
                x, k = -x, 10 - k
            least[k] = min(least[k], int(np.isin(x % 7, list(BULK[k][0])).sum()))
            nrows += 1
    check(f'D13(f) on {nrows} rows of {len(walk_sims)} simplices the bounds hold', all(least[k] >= BULK[k][1] for k in BULK),
          f'least counts {least}')

    # (g)
    big_pair = math.ceil((2 * bulk[1][1] - 100) / 7)
    carry8 = 3 * max(maxsize.values()) + 5 * 2
    from itertools import combinations_with_replacement
    tri = {abc: sum(BULK[x][1] for x in abc) - 200 for abc in combinations_with_replacement((1, 3, 5), 3)}
    check('D13(g) rank 3: two type-1 row classes of size >= 2 with independent points force a vertex class of '
          f'{big_pair} > 6 vertices, so at most 3 vertex classes have 3 or more vertices', big_pair > max(maxsize.values()))
    check('D13(g) rank 3: three rows with independent points put at least 40 vertices on 8 points, which carry at most '
          f'{carry8} (Theorem 60.2)', min(tri.values()) > carry8, str(tri))

    # (e)
    if '--search' in sys.argv:
        try:
            from ortools.sat.python import cp_model  # noqa: F401
            check('D13(e) CP-SAT: the class-level equations of a 7-rank-2 simplex have no solution with 4 classes '
                  'and off-diagonal values in [-3, 3]', class_search(4, 600) == 'INFEASIBLE')
        except ImportError:
            info('ortools missing: (e) skipped')

    print(('ALL CHECKS PASS' if not FAILS else f'{len(FAILS)} FAILED') + f'  ({time.time() - t0:.0f}s)')
    sys.exit(1 if FAILS else 0)


def class_search(k, secs):
    """CP-SAT on the class-level equations of §59: k classes, sizes n_c, signs t_c, values A[c][d] with A = <pi_c, y_d>
    mod 7 for points pi_c, y_d of F_7^2"""
    from ortools.sat.python import cp_model
    m = cp_model.CpModel()
    n = [m.NewIntVar(1, 99, '') for _ in range(k)]
    m.Add(sum(n) == 99)
    t = [m.NewIntVar(-1, 1, '') for _ in range(k)]
    for c in range(k):
        m.Add(t[c] != 0)
    P = [[m.NewIntVar(0, 6, '') for _ in range(2)] for _ in range(k)]
    Y = [[m.NewIntVar(0, 6, '') for _ in range(2)] for _ in range(k)]
    A = [[m.NewIntVar(-7, 7, '') if c == d else m.NewIntVar(-3, 3, '') for d in range(k)] for c in range(k)]
    m.Add(Y[0][0] == 1)                       # GL_2(F_7) acts on the points; normalise y_0 = (1, 0)
    m.Add(Y[0][1] == 0)
    for c in range(k):                        # every point is nonzero (no row or column is 0 mod 7)
        m.Add(P[c][0] + P[c][1] >= 1)
        m.Add(Y[c][0] + Y[c][1] >= 1)
    for c in range(k - 1):                    # order the classes by size
        m.Add(n[c] >= n[c + 1])
    for c in range(k):
        for d in range(k):
            q = [m.NewIntVar(0, 36, '') for _ in range(2)]
            for i in range(2):
                m.AddMultiplicationEquality(q[i], [P[c][i], Y[d][i]])
            mm = m.NewIntVar(-3, 12, '')
            m.Add(A[c][d] == q[0] + q[1] - 7 * mm)
    terms = {}

    def term(c, cc, d):
        key = (min(c, cc), max(c, cc), d)
        if key not in terms:
            z = m.NewIntVar(-49, 49, '')
            m.AddMultiplicationEquality(z, [A[c][d], A[cc][d]])
            w = m.NewIntVar(-49 * 99, 49 * 99, '')
            m.AddMultiplicationEquality(w, [n[d], z])
            terms[key] = w
        return terms[key]

    for c in range(k):
        for cc in range(c, k):
            x1, x2 = m.NewIntVar(-7, 7, ''), m.NewIntVar(-7, 7, '')
            m.AddMultiplicationEquality(x1, [t[c], A[cc][c]])
            m.AddMultiplicationEquality(x2, [t[cc], A[c][cc]])
            m.Add(sum(term(c, cc, d) for d in range(k)) + 7 * x1 + 7 * x2 == 49)
    sv = cp_model.CpSolver()
    sv.parameters.max_time_in_seconds = secs
    sv.parameters.num_workers = 8
    return sv.StatusName(sv.Solve(m))


if __name__ == '__main__':
    main()
