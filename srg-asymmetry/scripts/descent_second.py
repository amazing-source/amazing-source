"""DESCENT.md Part 5: exact checks for the first step of every kind, and for steps of index 49.

Every check can fail. Each line ends in PASS or FAIL; the script exits 1 on any FAIL. Lines marked INFO are
observations printed for the record. All decisions are exact (integers, flint ranks and kernels mod 7 and mod 5).
The control in (e) that enumerates short vectors of explicit lattices proposes candidates in floating point and
checks each one exactly; it only cross-checks the exact count.

  D5. (a) Lemma 18.1, the frozen row mod 5. V0 has rank 98 mod 5, its kernel mod 5 is spanned by the hub t, and
          t = -e_0 (mod 5); row 0 is the only row = 0 (mod 5). V V^T - t t^T = 49 I (the 100 vertices are a tight
          frame), and the same holds, with the same row, after a move, a circle step, two pair steps and a
          re-basing.
      (b) Proposition 19.1: every move at V0 is an up-move. The code of V0 mod 7 has equal blocks lying in the code
          P spanned by 1 and the columns of Q. AGL(1, 49) preserves P (Q -> +-Q) and is 2-transitive, and no 7-set
          containing 0 and 1 carries a word of P, so P has minimum weight >= 8. Control: adding a line indicator to
          P creates a word on that line.
      (c) Corollary 19.2: one move from V0 shrinks L. For two-line moves and pair moves (0; d; -d) with
          |d|^2 = 7, the 7-rank rises to 17 and the code of V0 lies in the new code. Controls: a circle step and
          the pair steps of (d) are steps whose codes are not nested.
      (d) Proposition 19.3, pair steps. V0^T (0; d; -d) = 7 (0; d; -d). For d of residue pattern (1, 2, 3) or
          (1, 1, 2, 2, 2), v = (0; d; -d) is a step of type (2, 2, 2) or (4, 6, 0). It gives an integral simplex
          with the same row 0, hub = t0 (mod 10) and 7-rank 17. These are not reflections.
      (e) Proposition 20.2, steps of index 49 in the line family. The 7 unimodular lattices N_{U,c} over
          U = <u, u'> are told apart by one residue per norm-49 vector; this count agrees with explicit lattices
          (controls, including uneven ones). No U = <u, u'> with u = (+-2; s = 1_l), u' = (0; s = 0), any
          differences, at most two points off the line, gives Z^s: none changes row 0.
      (f) Proposition 19.4, weight 10. Every s in F_7^49 of weight 10 with Qbar s = c 1 and 0, 1 in its support:
          there is none. The search goes through all C(47, 7) sets of seven more points, as D4(d) does for six.
          Its dependent sets and completing points are exactly those that the lines and circles predict, and a
          planted vector of weight 10 is found. With D4(d): the code {s : Qbar s in <1>} has no words of weight 9
          or 10, so the steps at V0 listed in Proposition 19.4 are all of them.

Usage: python3 -I descent_second.py          (about 5 minutes on 4 cores; writes nothing, prints the report)
       python3 -I descent_second.py --fast   (about 10 seconds: (a), (c), (d), the controls of (e) and (f))
"""
import itertools
import math
import os
import random
import sys
import time
from collections import defaultdict
from multiprocessing import Pool

import flint
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import descent_calibration as D  # noqa: E402
import descent_hub as Hb  # noqa: E402
import descent_steps as St  # noqa: E402
from descent_calibration import check, info  # noqa: E402

ELS, IDX = Hb.ELS, Hb.IDX
ONE = np.ones(99, dtype=np.int64)


def nm(M, p=7):
    return flint.nmod_mat([[int(x) % p for x in row] for row in np.atleast_2d(M)], p)


def rank_p(M, p=7):
    return nm(M, p).rank()


def nullspace7(M):
    X, k = nm(M).nullspace()
    return np.array([[int(X[i, j]) for j in range(k)] for i in range(X.nrows())], dtype=np.int64)


def pair_vector(pts, vals):
    v = np.zeros(99, dtype=np.int64)
    for p, t in zip(pts, vals):
        v[1 + IDX[p]] = t
        v[50 + IDX[p]] = -t
    return v


def zero_rows_mod5(V):
    return [i for i in range(len(V)) if not np.any(V[i] % 5)]


# ---------------------------------------------------------------- (a)

def part_a(V0, others):
    print('D5(a). Lemma 18.1: the frozen row is t = +-e_j (mod 5)')
    t = V0 @ ONE // 10
    ker = flint.nmod_mat((V0.T % 5).tolist(), 5).nullspace()
    check('V0 has rank 98 mod 5, and V0^T t = 490 * 1, so the kernel of V0^T mod 5 is spanned by t',
          rank_p(V0, 5) == 98 and ker[1] == 1 and np.array_equal(V0.T @ t, 490 * ONE))
    check('t = -e_0 (mod 5), and row 0 is the only row of V0 that is 0 mod 5',
          np.array_equal(t % 5, (-np.eye(99, dtype=np.int64)[0]) % 5) and zero_rows_mod5(V0) == [0])
    ok = True
    names = []
    for name, V in others:
        tt = V @ ONE // 10
        nz = [j for j in range(99) if tt[j] % 5]
        ok &= (np.array_equal(V @ V.T - np.outer(tt, tt), 49 * np.eye(99, dtype=np.int64)) and Hb.is_simplex(V)
               and len(nz) == 1 and zero_rows_mod5(V) == nz and tt[nz[0]] % 5 in (1, 4))
        if name:
            names.append(name)
    check('V V^T - t t^T = 49 I, and the rows = 0 (mod 5) are exactly the support of t mod 5 (one entry, +-1), at V0 '
          'and after: ' + ', '.join(names), ok and np.array_equal(V0 @ V0.T - np.outer(t, t), 49 * np.eye(99, dtype=np.int64)))
    info('a graph simplex has t = (+-7, ..., +-7), so t mod 5 has weight 99; the start has weight 1')


# ---------------------------------------------------------------- (b)

def perm_of(f):
    P = np.zeros((49, 49), dtype=np.int64)
    for y in ELS:
        P[IDX[f(y)], IDX[y]] = 1
    return P


def part_b(V0, C):
    print('D5(b). Proposition 19.1: every move at V0 is an up-move')
    t0 = time.time()
    Q = C[1:, 1:] % 7
    J = np.ones((49, 49), dtype=np.int64)
    CV = np.array(D.code_basis(V0), dtype=np.int64)
    Pgen = np.vstack([np.ones((1, 49), dtype=np.int64), (J - Q) % 7])
    dP = rank_p(Pgen)
    check('C_V0 has dimension 16, every word has equal blocks, and the blocks lie in P = <1, columns of Q> '
          '(dim P = 16 = rank of Q mod 7)',
          len(CV) == 16 and np.array_equal(CV[:, 1:50], CV[:, 50:99]) and dP == 16 and rank_p(Q) == 16
          and rank_p(np.vstack([Pgen, CV[:, 1:50]])) == dP)
    g = (3, 1)
    order, z = 1, g
    while z != (1, 0):
        z = Hb.mul(z, g)
        order += 1
    ok_sym = order == 48
    for f in (lambda y: Hb.mul(g, y), lambda y: ((y[0] + 1) % 7, y[1]), lambda y: (y[0], (y[1] + 1) % 7)):
        Pm = perm_of(f)
        QQ = (Pm @ Q @ Pm.T) % 7
        ok_sym &= np.array_equal(QQ, Q) or np.array_equal(QQ, (-Q) % 7)
    check('x -> (3 + i) x (order 48), x -> x + 1 and x -> x + i map Q to +-Q, so AGL(1, 49), which is 2-transitive, '
          'preserves P', ok_sym)
    K = nullspace7(Pgen)
    Hc = K.T % 7
    m = Hc.shape[0]
    p0, p1 = IDX[(0, 0)], IDX[(1, 0)]
    Bb, bpiv = St.rref_np(np.stack([Hc[:, p0], Hc[:, p1]]))
    nonpiv = [j for j in range(m) if j not in bpiv]

    def proj(u):
        u = u.copy() % 7
        for k, j in enumerate(bpiv):
            u = (u - u[j] * Bb[k]) % 7
        return u[nonpiv]
    rest = [y for y in range(49) if y not in (p0, p1)]
    Hp = np.stack([proj(Hc[:, y]) for y in rest])
    combos = np.array(list(itertools.combinations(range(47), 5)), dtype=np.int64)
    bad = 0
    for st in range(0, len(combos), 50000):
        _, r, _ = St.batch_rref(Hp[combos[st:st + 50000]])
        bad += int((r < 5).sum())
    check(f'no word of P has weight 1, and none of the {len(combos)} 7-sets containing 0 and 1 carries a nonzero word '
          f'of P; so P has minimum weight >= 8', len(bpiv) == 2 and bool(Hc[:, p0].any()) and bad == 0,
          f'{time.time() - t0:.0f}s')
    e = np.zeros(49, dtype=np.int64)
    line = [IDX[y] for y in Hb.line((0, 0), (1, 0))]
    e[line] = 1
    Kc = nullspace7(np.vstack([Pgen, e])).T % 7
    check('control: P + <1_l> has a word on the 7 points of the line l through 0 and 1', rank_p(Kc[:, line]) < 7)
    info('a move r has r_0 = 0 (Theorem 10.1); if r mod 7 were in C_V0 it would be (0; y; y) with y in P, y != 0, '
         'so |r|^2 >= 8 + 8 > 14')


# ---------------------------------------------------------------- (c), (d)

def build_others(V0):
    r = Hb.two_line_move((0, 0), Hb.SQ[0], Hb.NSQ[0], [0, 1] * 6)
    return [('a move', D.reflect(V0, r)), ('a circle step', St.step(V0, St.circle_step_vector())),
            ('two pair steps', St.step(V0, pair_vector([(0, 0), (1, 0), (2, 0)], [1, 2, 3]))),
            ('', St.step(V0, pair_vector([(0, 0), (1, 0), (2, 0), (3, 0), (4, 0)], [1, 1, 2, 2, 2]))),
            ('a re-basing', V0 - np.outer(V0[:, 7], np.eye(99, dtype=np.int64)[7] + 1))]


def part_c(V0, rng):
    print('D5(c). Corollary 19.2: one move from V0 shrinks L')
    moves = []
    while len(moves) < 30:
        p = ELS[rng.integers(49)]
        d1, d2 = Hb.SQ[rng.integers(len(Hb.SQ))], Hb.NSQ[rng.integers(len(Hb.NSQ))]
        moves.append(('two-line', Hb.two_line_move(p, d1, d2, [int(c) for c in rng.integers(0, 2, 12)])))
    while len(moves) < 50:
        pts = [ELS[k] for k in rng.choice(49, 4, replace=False)]
        moves.append(('pair', pair_vector(pts, [1, 1, 1, 2] * np.array([1 if c else -1 for c in rng.integers(0, 2, 4)]))))
    ok, kinds = True, defaultdict(int)
    for kind, r in moves:
        mv = int(r @ r) == 14 and not np.any(V0.T @ r % 7)
        V1 = D.reflect(V0, r)
        ok &= mv and Hb.is_simplex(V1) and rank_p(V1) == 17 and rank_p(np.hstack([V0, V1])) == 17
        kinds[kind] += 1
    check('30 two-line moves and 20 pair moves (0; d; -d), |d|^2 = 7: each is a move, the 7-rank rises to 17 and '
          'C_V0 lies in C_V1 (so L_V1 lies in L_V0, and every 7-neighbour step at V1 keeps row 0)', ok, dict(kinds))


def part_d(V0, rng):
    print('D5(d). Proposition 19.3: pair steps')
    d = rng.integers(-3, 4, 49)
    x = np.concatenate([[0], d, -d])
    check('V0^T (0; d; -d) = 7 (0; d; -d) for a random d', np.array_equal(V0.T @ x, 7 * x))
    t0 = V0 @ ONE // 10
    out = []
    for name, pts, vals in [('(2,2,2)', [(0, 0), (1, 0), (2, 0)], [1, 2, 3]),
                            ('(2,2,2)', [(0, 0), (3, 5), (1, 6)], [1, 2, 3]),
                            ('(4,6,0)', [(0, 0), (1, 0), (2, 0), (3, 0), (4, 0)], [1, 1, 2, 2, 2]),
                            ('(4,6,0)', [(0, 0), (1, 3), (5, 2), (6, 6), (2, 4)], [1, -1, 2, 2, -2])]:
        v = pair_vector(pts, vals)
        typ = St.TYPE_OF.get(St.pattern([int(a) for a in v if a % 7]))
        V1 = St.step(V0, v)
        ok = (typ is not None and ''.join(str(typ).split()) == name and St.reflection_vector([int(a) % 7 for a in v if a % 7]) is None
              and V1 is not None and Hb.is_simplex(V1) and np.array_equal(V1[0], V0[0])
              and np.array_equal((V1 @ ONE // 10) % 10, t0 % 10) and rank_p(V1) == 17)
        nest = rank_p(np.hstack([V0, V1])) if V1 is not None else None
        out.append((name, ok, D.excess(V1) if V1 is not None else None, nest))
    check('pair steps of types (2, 2, 2) and (4, 6, 0) (two of each, aligned and spread points): not reflections; '
          'each gives an integral simplex with row 0 and hub = t0 (mod 10) kept, and 7-rank 17',
          all(o[1] for o in out))
    check('control for (c): their codes are not nested in C_V0 (rank [V0 | V1] > 17), and neither is the circle '
          'step of D4(b)',
          all(o[3] > 17 for o in out) and rank_p(np.hstack([V0, St.step(V0, St.circle_step_vector())])) > 17,
          'rank [V0|V1]: ' + ', '.join(str(o[3]) for o in out))
    info('excess after the pair steps (V0: 3724): ' + ', '.join(f'{o[0]} {o[2]}' for o in out))


# ---------------------------------------------------------------- (e) index 49

DIRS8 = [(0, 1)] + [(1, b) for b in range(7)]


def hensel_lift(U):
    """integer lifts L0, L1 of the rows of U (totally isotropic mod 7) with L_j . L_k = 0 mod 49"""
    s = U.shape[1]
    u = [U[0] % 7, U[1] % 7]
    G = np.zeros((3, 2 * s), dtype=np.int64)
    rhs = np.zeros(3, dtype=np.int64)
    for e, (j, k) in enumerate([(0, 0), (0, 1), (1, 1)]):
        val = int(u[j] @ u[k])
        assert val % 7 == 0
        rhs[e] = (-(val // 7)) % 7
        G[e, j * s:(j + 1) * s] += u[k]
        G[e, k * s:(k + 1) * s] += u[j]
    R, rk = nm(np.hstack([G % 7, rhs[:, None]])).rref()
    z = np.zeros(2 * s, dtype=np.int64)
    for i in range(rk):
        row = [int(R[i, j]) for j in range(2 * s + 1)]
        piv = next(j for j in range(2 * s) if row[j])
        z[piv] = row[2 * s]
    L = [u[0] + 7 * z[:s], u[1] + 7 * z[s:]]
    assert all(int(L[j] @ L[k]) % 49 == 0 for j, k in [(0, 0), (0, 1), (1, 1)])
    return L


def norm49_in_U(U):
    s = U.shape[1]
    out = []
    for al in range(7):
        for be in range(7):
            if al == 0 and be == 0:
                continue
            y = (al * U[0] + be * U[1]) % 7
            opts = [[0] if yi == 0 else [x for x in range(-7, 8) if x % 7 == yi and x != 0 and x * x <= 49] for yi in y]
            acc = []

            def rec(i, rem):
                if i == s:
                    if rem == 0:
                        out.append((al, be, tuple(acc)))
                    return
                for x in opts[i]:
                    if x * x <= rem:
                        acc.append(x)
                        rec(i + 1, rem - x * x)
                        acc.pop()
            rec(0, 49)
    return out


def lift_classes(U):
    """number of norm-1 vectors (with sign) of each N_{U,c}, c in F_7: w/7 lies in N_{U,c} for exactly one c"""
    L = hensel_lift(U)
    cnt = defaultdict(int)
    for al, be, w in norm49_in_U(U):
        w = np.array(w, dtype=np.int64)
        yy, om = (L[0], -be) if be % 7 else (L[1], al)
        a = int(w @ yy)
        cnt[((a // 7) * pow(om % 7, 5, 7)) % 7] += 1
    return [cnt[c] for c in range(7)]


def lattice_rows(U, c):
    """rows = 7 * (a basis of N_{U,c})"""
    s = U.shape[1]
    L0, L1 = hensel_lift(U)
    A = U % 7

    def solve(rhs):
        R, rk = nm(np.hstack([A, np.array(rhs)[:, None] % 7])).rref()
        z = np.zeros(s, dtype=np.int64)
        for i in range(rk):
            row = [int(R[i, j]) for j in range(s + 1)]
            z[next(j for j in range(s) if row[j])] = row[s]
        return z
    z, zp = solve([0, c]), solve([-c, 0])
    K = nullspace7(A)
    gens = [49 * np.eye(s, dtype=np.int64)[i] for i in range(s)] + [7 * K[:, j] for j in range(K.shape[1])]
    gens += [L0 + 7 * z, L1 + 7 * zp]
    H = flint.fmpz_mat([list(map(int, g)) for g in gens]).hnf()
    return np.array([[int(H[i, j]) for j in range(s)] for i in range(s)], dtype=np.int64)


def norm49_count(B7):
    """vectors of norm 49 in the lattice spanned by the rows of B7 (float Fincke-Pohst proposals, exact check)"""
    s = B7.shape[0]
    Bl = flint.fmpz_mat([list(map(int, r)) for r in B7]).lll()
    Bl = np.array([[int(Bl[i, j]) for j in range(s)] for i in range(s)], dtype=np.int64)
    R = np.linalg.cholesky((Bl @ Bl.T).astype(float)).T
    x = np.zeros(s, dtype=np.int64)
    found = [0]

    def rec(k, partial):
        if k < 0:
            v = x @ Bl
            found[0] += int(v @ v) == 49
            return
        c = -sum(R[k, j] * x[j] for j in range(k + 1, s)) / R[k, k]
        span = (max(0.0, 49.5 - partial) ** 0.5) / R[k, k]
        for xk in range(int(np.ceil(c - span)), int(np.floor(c + span)) + 1):
            x[k] = xk
            dd = (R[k, k] * (xk - c)) ** 2
            if partial + dd <= 49.5:
                rec(k - 1, partial + dd)
        x[k] = 0
    rec(s - 1, 0.0)
    det = flint.fmpz_mat([[int(a) for a in r] for r in (B7 @ B7.T)]).det()
    return found[0], int(det) == 49 ** s


def col_feats(cols):
    f = np.zeros(28, dtype=np.int64)
    for (x, y) in cols:
        x, y = x % 7, y % 7
        if x == 0 and y == 0:
            continue
        f[0] += x * x
        f[1] += x * y
        f[2] += y * y
        for li, (al, be) in enumerate(DIRS8):
            e = (al * x + be * y) % 7
            if e:
                f[3 + 3 * li + St.CLS[e] - 1] += 1
        f[27] += 1
    return f


_PC = {}


def naive_pairs(f):
    tot = 0
    for li in range(8):
        k = tuple(int(a) for a in f[3 + 3 * li: 6 + 3 * li])
        if k not in _PC:
            _PC[k] = St.pairs_count(*k) if sum(k) else 0
        tot += _PC[k]
    return tot


def part_e(fast):
    print('D5(e). Proposition 20.2: steps of index 49 in the line family')
    t0 = time.time()
    LO = {}
    for p in range(7):
        for q in range(7):
            a, b = (p, q), ((1 - p) % 7, (-q) % 7)
            LO[min(a, b)] = [a, b]
    LO = [LO[k] for k in sorted(LO)]
    OO = {}
    for p in range(7):
        for q in range(7):
            if (p, q) != (0, 0):
                a, b = (p, q), ((-p) % 7, (-q) % 7)
                OO[min(a, b)] = [a, b]
    OO = [OO[k] for k in sorted(OO)]
    # controls: two block-diagonal U (all 7 lifts are Z^s) and two uneven members of the line family
    ctl = [np.array([[1, 1, 1, 2, 0, 0, 0], [0, 0, 0, 0, 1, 2, 3]]),
           np.array([[1, 1, 2, 2, 3, 3, 0, 0, 0], [0, 0, 0, 0, 0, 0, 1, 2, 3]])]
    rng = np.random.default_rng(7)
    while len(ctl) < 4:
        cols = [(2, 0)]
        for o in sorted(rng.integers(0, len(LO), 7).tolist()):
            cols += [c for c in LO[o] if c != (0, 0)]
        f = col_feats(cols)
        if f[0] % 7 or f[1] % 7 or f[2] % 7 or f[3:6].sum() == 0 or f[27] > 13 or naive_pairs(f) < f[27]:
            continue
        U = np.array(cols, dtype=np.int64).T % 7
        if len(set(lift_classes(U))) > 1:
            ctl.append(U)
    ok, rep = True, []
    for U in ctl:
        lc = lift_classes(U)
        ex = [norm49_count(lattice_rows(U, c)) for c in range(7)]
        ok &= all(e[1] for e in ex) and [e[0] for e in ex] == lc
        rep.append(f's={U.shape[1]}: {lc}')
    check('the residue count of norm-1 vectors per lift equals a direct count in the 7 explicit lattices N_{U,c} '
          '(each unimodular), for two block-diagonal U and two uneven members of the line family', ok, '; '.join(rep))
    if fast:
        info('--fast: line-family search skipped')
        return
    lf = np.array([col_feats(o) for o in LO]).astype(np.int16)
    of = np.array([col_feats(o) for o in OO])
    combos = np.array(list(itertools.combinations_with_replacement(range(len(LO)), 7)), dtype=np.int64)
    F = np.tile(col_feats([(2, 0)]).astype(np.int16), (len(combos), 1))
    for j in range(7):
        F += lf[combos[:, j]]
    F = F.astype(np.int64)
    key = (F[:, 0] % 7) * 49 + (F[:, 1] % 7) * 7 + (F[:, 2] % 7)
    groups = defaultdict(list)
    for i, k in enumerate(key):
        groups[int(k)].append(i)
    surv, iso = [], 0
    for k_off in range(3):
        for oc in itertools.combinations_with_replacement(range(len(OO)), k_off):
            Fo = of[list(oc)].sum(axis=0) if oc else np.zeros(28, dtype=np.int64)
            idx = groups.get(int(((-Fo[0]) % 7) * 49 + ((-Fo[1]) % 7) * 7 + ((-Fo[2]) % 7)), [])
            if not idx:
                continue
            FF = F[idx] + Fo[None, :]
            for j in np.nonzero(FF[:, 3:6].sum(axis=1) > 0)[0]:
                iso += 1
                if naive_pairs(FF[j]) >= FF[j][27]:
                    surv.append((idx[j], oc))
    hits, best = 0, 0
    for ci, oc in surv:
        cols = [(2, 0)]
        for o in combos[ci]:
            cols += [c for c in LO[o] if c != (0, 0)]
        for o in oc:
            cols += OO[o]
        U = np.array(cols, dtype=np.int64).T % 7
        lc = lift_classes(U)
        best = max(best, max(lc) / (2 * U.shape[1]))
        hits += max(lc) >= 2 * U.shape[1]
    check(f'line family (7 line points, at most 2 points off the line): {iso} totally isotropic 2-dim U, {len(surv)} '
          f'pass the naive pair count, and no lift N_{{U,c}} has s pairs of norm-1 vectors', hits == 0 and iso > 0,
          f'best lift reaches {best:.2f} of the s pairs needed; {time.time() - t0:.0f}s')


# ---------------------------------------------------------------- (f) weight 10

INV7 = np.array([0, 1, 4, 5, 2, 3, 6], dtype=np.int64)


def syndrome_setup(C):
    """H = row-reduced Qbar (16 x 49) and h0 = H s1 with Qbar s1 = 1, as in D4(d)"""
    Qm = (C[1:, 1:] % 7).astype(np.int64)
    R, rk = flint.nmod_mat(Qm.tolist(), 7).rref()
    H = np.array([[int(R[i, j]) for j in range(49)] for i in range(rk)], dtype=np.int64)
    Ma = flint.nmod_mat([list(map(int, Qm[i])) + [1] for i in range(49)], 7).rref()[0]
    s1 = np.zeros(49, dtype=np.int64)
    for i in range(Ma.nrows()):
        row = [int(Ma[i, j]) for j in range(50)]
        piv = [j for j in range(49) if row[j]]
        if piv:
            s1[piv[0]] = row[49]
    return Qm, H, H @ s1 % 7, s1


def project_out(H, h0, p0, p1):
    """the 49 columns of H modulo span(H_p0, H_p1, h0): a 13 x 49 matrix"""
    Bb, bpiv = St.rref_np(np.stack([H[:, p0], H[:, p1], h0]))
    assert len(bpiv) == 3
    nonpiv = [j for j in range(H.shape[0]) if j not in bpiv]

    def proj(u):
        u = u.copy() % 7
        for k, j in enumerate(bpiv):
            u = (u - u[j] * Bb[k]) % 7
        return u[nonpiv]
    return np.stack([proj(H[:, y]) for y in range(49)], axis=1)


def batch_rref16(A):
    """row-reduce a batch (B, m, n) of int16 matrices mod 7; returns R, ranks, pivot columns"""
    Bn, m, n = A.shape
    A = A.copy()
    r = np.zeros(Bn, dtype=np.int64)
    pc = np.full((Bn, m), -1, dtype=np.int64)
    ar = np.arange(Bn)
    rowidx = np.arange(m)[None, :]
    inv16 = INV7.astype(np.int16)
    for j in range(n):
        cand = (A[:, :, j] != 0) & (rowidx >= r[:, None])
        has = cand.any(axis=1)
        if not has.any():
            continue
        first = np.argmax(cand, axis=1)
        bi, fi, ri = ar[has], first[has], r[has]
        tmp = A[bi, fi, :].copy()
        A[bi, fi, :] = A[bi, ri, :]
        A[bi, ri, :] = tmp
        A[bi, ri, :] = (A[bi, ri, :] * inv16[A[bi, ri, j]][:, None]) % 7
        fac = A[bi, :, j].copy()
        fac[np.arange(len(bi)), ri] = 0
        A[bi] = (A[bi] - fac[:, :, None] * A[bi, ri, :][:, None, :]) % 7
        pc[bi, ri] = j
        r[bi] += 1
    return A, r, pc


def scan7(Hp, rest, cs_local, p0, p1):
    """for each 7-set S (rows of cs_local, indices into rest): S dependent mod the base (low), or every point y with
    Hp_y in the span of Hp_S (hits). Returns hits as S + (y,) and low S, in point labels."""
    k, nd = cs_local.shape[1], Hp.shape[0]
    cs = rest[cs_local.astype(np.int64)]
    R, r, pc = batch_rref16(np.transpose(Hp[:, cs], (1, 2, 0)).astype(np.int16))
    full = r == k
    low = [tuple(int(v) for v in cs[i]) for i in np.nonzero(~full)[0]]
    idx = np.nonzero(full)[0]
    R, pc, b = R[idx].astype(np.int64), pc[idx], len(idx)
    if b == 0:
        return [], low
    nf = nd - k
    ispiv = np.zeros((b, nd), dtype=bool)
    ispiv[np.arange(b)[:, None], pc] = True
    free = np.nonzero(~ispiv)[1].reshape(b, nf)
    Z = np.zeros((b, nf, nd), dtype=np.float32)
    Z[np.arange(b)[:, None], np.arange(nf)[None, :], free] = 1
    for i in range(k):
        Z[np.arange(b)[:, None], np.arange(nf)[None, :], pc[:, i][:, None].repeat(nf, 1)] = \
            (-R[np.arange(b)[:, None], i, free]) % 7
    prod = np.matmul(Z, Hp.astype(np.float32))          # exact: |entries| <= 13 * 36
    inspan = ~((prod.astype(np.int64) % 7).any(axis=1))
    inspan[:, p0] = False
    inspan[:, p1] = False
    inspan[np.arange(b)[:, None], cs[idx]] = False
    return [tuple(int(v) for v in cs[idx[i]]) + (int(y),) for i, y in zip(*np.nonzero(inspan))], low


_W = {}


def _scan_init(Hp, rest, p0, p1):
    comb5 = np.array(list(itertools.combinations(range(47), 5)), dtype=np.int16)
    _W.update(Hp=Hp, rest=rest, p0=p0, p1=p1, comb5=comb5,
              start=np.searchsorted(comb5[:, 0], np.arange(48), side='left'))


def _scan_job(ab):
    """all 7-sets whose two smallest elements are a < b"""
    a, b = ab
    tail = _W['comb5'][_W['start'][b + 1]:]
    hits, low = [], []
    for st in range(0, len(tail), 60000):
        part = tail[st:st + 60000]
        cs = np.concatenate([np.full((len(part), 1), a, dtype=np.int16),
                             np.full((len(part), 1), b, dtype=np.int16), part], axis=1)
        h, lo = scan7(_W['Hp'], _W['rest'], cs, _W['p0'], _W['p1'])
        hits += h
        low += lo
    return hits, low


def weight10_words(H, h0, supports, p0, p1):
    words = {}
    for T in supports:
        for s, c in St.solutions(H, h0, list(T)):
            if sum(1 for a in s if a) == 10 and s[p0] and s[p1]:
                words[s] = c
    return words


def candidate_supports(hits, low, p0, p1):
    Ts = {tuple(sorted((p0, p1) + h)) for h in hits}
    for S in low:
        for y in range(49):
            if y not in S and y not in (p0, p1):
                Ts.add(tuple(sorted((p0, p1) + S + (y,))))
    return Ts


def predicted_by_lines_and_circles(p0, p1):
    """the dependent 7-sets and the (7-set, completing point) pairs that the lines and circles alone produce"""
    lines = {frozenset(IDX[y] for y in Hb.line(p, dd)) for p in ELS for dd in Hb.DIRS}
    nrm = lambda z: (z[0] * z[0] + z[1] * z[1]) % 7  # noqa: E731
    circles = {frozenset(IDX[y] for y in ELS if nrm(((y[0] - p[0]) % 7, (y[1] - p[1]) % 7)) == r)
               for p in ELS for r in range(1, 7)}
    rest = [y for y in range(49) if y not in (p0, p1)]
    low, hits = set(), set()
    for L in lines | circles:
        core = sorted(L - {p0, p1})
        if len(core) <= 7:
            others = [y for y in rest if y not in core]
            for extra in itertools.combinations(others, 7 - len(core)):
                low.add(tuple(sorted(core + list(extra))))
    for L in lines | circles:
        core = sorted(L - {p0, p1})
        if len(core) > 8:
            continue
        for y in core:
            base = [z for z in core if z != y]
            others = [z for z in rest if z not in core]
            for extra in itertools.combinations(others, 7 - len(base)):
                S = tuple(sorted(base + list(extra)))
                if S not in low:
                    hits.add(S + (y,))
    return low, hits, len(lines), len(circles)


def part_f(C, fast):
    print('D5(f). Proposition 19.4: no s of weight 10 with Qbar s = c 1')
    Qm, H, h0, s1 = syndrome_setup(C)
    p0, p1 = IDX[(0, 0)], IDX[(1, 0)]
    rest = np.array([y for y in range(49) if y not in (p0, p1)], dtype=np.int64)
    # planted control: replace the target h0 by H s_p for a random s_p of weight 10 through 0 and 1
    t0, ok_ctl = time.time(), True
    for trial in range(2):
        rnd = random.Random(100 + trial)
        pts = [p0, p1] + rnd.sample(list(rest), 8)
        sp = np.zeros(49, dtype=np.int64)
        for y in pts:
            sp[y] = rnd.randrange(1, 7)
        hp = H @ sp % 7
        Hp = project_out(H, hp, p0, p1)
        pos = {int(y): k for k, y in enumerate(rest)}
        own = [sorted(pos[y] for y in c7) for c7 in itertools.combinations(pts[2:], 7)]
        rand7 = set()
        while len(rand7) < 100000:
            rand7.add(tuple(sorted(rnd.sample(range(47), 7))))
        cs = np.array(own + sorted(rand7), dtype=np.int16)
        hits = []
        for st in range(0, len(cs), 60000):
            hits += scan7(Hp, rest, cs[st:st + 60000], p0, p1)[0]
        mine = [h for h in hits if set((p0, p1) + h) == set(pts)]
        words = weight10_words(H, hp, candidate_supports(mine, [], p0, p1), p0, p1)
        ok_ctl &= len(mine) == 8 and any(np.array_equal(np.array(s), sp * k % 7) for s in words for k in range(1, 7))
    check('planted control: with target H s_p for a random s_p of weight 10 through 0 and 1, the scan (on the 8 own '
          '7-sets among 100000 random ones) finds all 8 completions and s_p, in 2 trials', ok_ctl,
          f'{time.time() - t0:.0f}s')
    if fast:
        info('--fast: full weight-10 search skipped')
        return
    t0 = time.time()
    Hp = project_out(H, h0, p0, p1)
    jobs = sorted(((a, b) for a in range(47) for b in range(a + 1, 42)), key=lambda ab: -math.comb(46 - ab[1], 5))
    hits, low = [], []
    with Pool(min(4, os.cpu_count() or 1), initializer=_scan_init, initargs=(Hp, rest, p0, p1)) as pool:
        for h, lo in pool.imap_unordered(_scan_job, jobs, chunksize=1):
            hits += h
            low += lo
    t_scan = time.time() - t0
    plow, phits, nl, nc = predicted_by_lines_and_circles(p0, p1)
    check(f'the scan of all {math.comb(47, 7)} 7-sets finds exactly the dependent sets and completions that the '
          f'{nl} lines and {nc} circles predict: {len(plow)} dependent 7-sets and {len(phits)} completions',
          set(low) == plow and set(hits) == phits and len(low) == len(set(low)) and len(hits) == len(set(hits)),
          f'found {len(low)} and {len(hits)}; {t_scan:.0f}s')
    Ts = candidate_supports(hits, low, p0, p1)
    words = weight10_words(H, h0, Ts, p0, p1)
    check(f'no solution of weight 10 with 0 and 1 in its support, on any of the {len(Ts)} candidate supports',
          not words, f'{len(words)} words; {time.time() - t0:.0f}s')
    info('with D4(d) and the 2-transitive maps x -> lambda x + b (Q -> +-Q): every nonzero s with Qbar s in <1> '
         'and weight at most 10 is a multiple of a line (weight 7, c != 0) or of a circle word (weight 8, c = 0)')


def main():
    fast = '--fast' in sys.argv
    t0 = time.time()
    rng = np.random.default_rng(20261209)
    C = D.paley_conference50()
    V0 = D.frey_simplex(C)
    part_a(V0, build_others(V0))
    if fast:
        info('--fast: (b) skipped')
    else:
        part_b(V0, C)
    part_c(V0, rng)
    part_d(V0, rng)
    part_e(fast)
    part_f(C, fast)
    print(f'{"ALL CHECKS PASS" if not D.FAILS else "FAILED: " + "; ".join(D.FAILS)}  ({time.time() - t0:.0f}s)')
    sys.exit(1 if D.FAILS else 0)


if __name__ == '__main__':
    main()
