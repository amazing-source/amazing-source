"""DESCENT.md Part 4: exact checks for the wider steps (7-neighbour steps) and the frozen row.

Every check can fail. Each line ends in PASS or FAIL; the script exits 1 on any FAIL. Lines marked INFO are
observations printed for the record. All decisions are exact (integers, flint ranks and kernels mod 7, exact
fractions). The linear programs in (c) are floating point and only feed INFO lines.

  A 7-neighbour step at V is V' = gV with g rational orthogonal, V' integral and [Z^99 : Z^99 n g^-1 Z^99] = 7.
  Then g^-1 Z^99 = N_v, the Kneser 7-neighbour of Z^99 along an isotropic v in F_7^99, and V' is integral iff
  V^T v = 0 (mod 7). With S = supp v, the step replaces the rows S of V by W^T V_S / 7, where the columns w_k/7 of
  W/7 are the norm-1 vectors of the neighbour of Z^S along v_S (w_k = k v (mod 7), |w_k|^2 = 49, W^T W = 49 I).

  D4. (a) Theorem 14.2, the 13 types. Normalize v_S by signs to entries 1, 2, 3, counted (a, b, c). The theta
          count of norm-49 vectors w = k v (mod 7) gives exactly s pairs (so N_v = Z^s) for 33 triples with
          s <= 49, 13 up to rotation; it never gives more. A brute-force count on random v agrees. Each type's W
          is built and has W^T W = 49 I. Eight types are reflections (a vector r = lambda v of norm 7 or 14
          exists); five are not.
      (b) Steps at the start. The replacement rule reproduces a norm-14 move (two-line family). An explicit
          non-reflection step of type (4, 6, 0), from the circle N(y) = 1 with two split points, gives an integral
          simplex with the same row 0, hub = t0 (mod 10) and 7-rank 17.
      (c) Proposition 15.2, the count on Z v + 7 Z^S. At a frozen-row simplex with c = 1 (signs normalized), every
          v with v_0 != 0 of a reflection type or of type (2, 2, 2) fails Theorem 10.1's count on some vector of
          Z v + 7 Z^S. Controls: the steps of (b) pass it. The other four types leave survivors (INFO), and the
          moment LP on the column slices of V' is feasible for a sample of them (INFO).
      (d) Exhaustive low-weight search at the start: every s in F_7^49 of weight <= 9 with Qbar s = c 1 and 0, 1
          in its support. Only the line F_7 (c != 0, weight 7) and the 7 circles through 0 and 1 (c = 0, weight 8)
          occur; the dependency counts are exactly those that lines and circles predict; a planted vector of
          weight 9 is found.
      (e) Theorem 15.3: no 7-neighbour step at the start changes row 0 (residue patterns of the lines, with split
          points and antisymmetric pairs, match no type of size 8 to 10).

Usage: python3 -I descent_steps.py          (about 5 minutes; writes nothing, prints the report)
       python3 -I descent_steps.py --fast   (about 1 minute: skips the exhaustive search (d) and (e))
"""
import collections
import itertools
import os
import random
import sys
import time
from fractions import Fraction as Fr

import flint
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import descent_calibration as D  # noqa: E402
import descent_hub as Hb  # noqa: E402
from descent_calibration import check, info  # noqa: E402

ELS, IDX = Hb.ELS, Hb.IDX
ONE = np.ones(99, dtype=np.int64)
CLS = {1: 1, 6: 1, 2: 2, 5: 2, 3: 3, 4: 3}
INV = np.array([0, 1, 4, 5, 2, 3, 6], dtype=np.int64)
REFLECTION_TYPES = [(3, 1, 0), (7, 0, 0), (1, 1, 1), (2, 3, 0), (5, 0, 1), (6, 2, 0), (10, 1, 0), (14, 0, 0)]
OTHER_TYPES = [(2, 2, 2), (1, 4, 2), (1, 3, 4), (3, 3, 3), (4, 6, 0)]


def rots(t):
    return [t, (t[2], t[0], t[1]), (t[1], t[2], t[0])]


def canon(t):
    return min(rots(t))


def pattern(vals):
    cnt = [0, 0, 0]
    for x in vals:
        cnt[CLS[x % 7] - 1] += 1
    return tuple(cnt)


TYPE_OF = {}
for _t in REFLECTION_TYPES + OTHER_TYPES:
    for _r in rots(_t):
        TYPE_OF[_r] = _t


# ---------------------------------------------------------------- (a) the classification
TH = {1: {1: 1, 36: 1}, 2: {4: 1, 25: 1}, 3: {9: 1, 16: 1}}     # x = r (mod 7), x^2 <= 49, by class of r


def poly_pow(p, e, T=49):
    out = [0] * (T + 1)
    out[0] = 1
    for _ in range(e):
        new = [0] * (T + 1)
        for i, x in enumerate(out):
            if x:
                for j, y in p.items():
                    if i + j <= T:
                        new[i + j] += x * y
        out = new
    return out


_PW = {}


def coef49(n1, n2, n3):
    """number of w with |w|^2 = 49 and residues in the classes (n1 of class 1, n2 of class 2, n3 of class 3)"""
    def pw(c, e):
        if (c, e) not in _PW:
            _PW[(c, e)] = poly_pow(TH[c], e)
        return _PW[(c, e)]
    a, b, c = pw(1, n1), pw(2, n2), pw(3, n3)
    tot = 0
    for i in range(50):
        if a[i]:
            for j in range(50 - i):
                if b[j]:
                    tot += a[i] * b[j] * c[49 - i - j]
    return tot


def pairs_count(a, b, c):
    # k = 1 keeps the classes, k = 2 sends (a, b, c) to classes (c, a, b), k = 3 to (b, c, a)
    return coef49(a, b, c) + coef49(c, a, b) + coef49(b, c, a)


def norm49_vectors(v):
    """all w with w = k v (mod 7) for k in {1, 2, 3} and |w|^2 = 49 (one of each pair +-w)"""
    out = []
    for k in (1, 2, 3):
        opts = [[x for x in range(-7, 8) if x % 7 == (k * vi) % 7 and x * x <= 49] for vi in v]

        def rec(i, acc, rem):
            if i == len(v):
                if rem == 0:
                    out.append(tuple(acc))
                return
            for x in opts[i]:
                if x * x <= rem:
                    acc.append(x)
                    rec(i + 1, acc, rem - x * x)
                    acc.pop()
        rec(0, [], 49)
    return out


def reflection_vector(v):
    for lam in (1, 2, 3):
        opts = [[x for x in range(-3, 4) if x % 7 == (lam * vi) % 7] for vi in v]
        for r in itertools.product(*opts):
            if sum(x * x for x in r) in (7, 14):
                return r
    return None


def part_a():
    print('D4(a). The 7-neighbours of Z^s isometric to Z^s (Theorem 14.2)')
    sols, more = [], []
    for s in range(1, 50):
        for a in range(s + 1):
            for b in range(s + 1 - a):
                c = s - a - b
                if (a + 4 * b + 2 * c) % 7:
                    continue
                tot = pairs_count(a, b, c)
                if tot == s:
                    sols.append((a, b, c))
                elif tot > s:
                    more.append((a, b, c))
    classes = sorted({canon(t) for t in sols})
    expect = sorted({canon(t) for t in REFLECTION_TYPES + OTHER_TYPES})
    check('the theta count gives exactly s pairs of norm-1 vectors for 33 triples (a, b, c) with s <= 49, which form '
          'the 13 types up to rotation; it never gives more than s', len(sols) == 33 and classes == expect and not more,
          f'{len(sols)} triples, {len(classes)} types')
    rng = random.Random(7)
    ok, tried = True, 0
    while tried < 300:
        s = rng.randrange(3, 9)
        v = [rng.randrange(1, 7) for _ in range(s)]
        if sum(x * x for x in v) % 7:
            continue
        tried += 1
        p = pattern(v)
        ok &= len(norm49_vectors(v)) == pairs_count(*p)
    check('brute force on 300 random isotropic v of length 3 to 8 (all entries nonzero) agrees with the theta count', ok)
    ok, rows = True, []
    for t in REFLECTION_TYPES + OTHER_TYPES:
        v = [1] * t[0] + [2] * t[1] + [3] * t[2]
        W = np.array(norm49_vectors(v), dtype=np.int64).T
        s = len(v)
        ok &= W.shape == (s, s) and np.array_equal(W.T @ W, 49 * np.eye(s, dtype=np.int64))
        refl = reflection_vector(v)
        ok &= (refl is not None) == (t in REFLECTION_TYPES)
        rows.append((s, t, 'reflection, r = ' + str(refl) if refl else 'not a reflection'))
    check('each type has an explicit W with W^T W = 49 I; exactly the 8 listed types have a vector r = lambda v of norm '
          '7 or 14 (reflections), the 5 others have none', ok)
    for s, t, txt in rows:
        info(f's = {s:2d}  (a, b, c) = {t}: {txt}')
    v = [1, 1, 2, 2, 3, 3]
    W = np.array(norm49_vectors(v), dtype=np.int64).T
    info(f'type (2, 2, 2): v = {v}, W = {W.tolist()}')


# ---------------------------------------------------------------- (b) steps at the start
def step(V, v):
    """the 7-neighbour step along v (support S, N_v = Z^99 assumed); returns V' or None"""
    S = [i for i in range(len(v)) if v[i] % 7]
    W = np.array(norm49_vectors([int(x) % 7 for x in v[S]]), dtype=np.int64).T
    if W.shape != (len(S), len(S)) or not np.array_equal(W.T @ W, 49 * np.eye(len(S), dtype=np.int64)):
        return None
    blk = W.T @ V[S]
    if np.any(blk % 7):
        return None
    V1 = V.copy()
    V1[S] = blk // 7
    return V1


def signed_perm_equal(A, B):
    """A = P B for a signed permutation P of rows"""
    key = lambda M: sorted(tuple(r) if tuple(r) >= tuple(-r) else tuple(-r) for r in M)  # noqa: E731
    return key(A) == key(B)


CIRCLE = [(0, 1), (0, 6), (1, 0), (2, 2), (2, 5), (5, 2), (5, 5), (6, 0)]          # N(y) = 1, in this order
CIRCLE_S = [1, 1, 1, -1, -1, -1, -1, 1]                                           # the circle functional


def circle_step_vector():
    v = np.zeros(99, dtype=np.int64)
    split = {(1, 0): 4, (2, 2): 3}                  # s(y) = 1 as 4 + 4, s(y) = -1 as 3 + 3
    for y, val in zip(CIRCLE, CIRCLE_S):
        if y in split:
            v[1 + IDX[y]] = split[y]
            v[50 + IDX[y]] = split[y]
        else:
            v[1 + IDX[y]] = val
    return v


def part_b(V0):
    print('D4(b). Steps at the start')
    r = Hb.two_line_move(Hb.ELS[3], Hb.SQ[0], Hb.NSQ[0], [0, 1] * 6)
    V1 = step(V0, r)
    sr = V0 - r[:, None] * (V0.T @ r)[None, :] // 7
    check('the replacement rule reproduces the move s_r V0 of a two-line vector r (type (14, 0, 0)), up to a signed '
          'permutation of rows', V1 is not None and signed_perm_equal(V1, sr))
    v = circle_step_vector()
    p = pattern([int(x) for x in v[v % 7 != 0]])
    V1 = step(V0, v)
    t0, t1 = V0 @ ONE // 10, (V1 @ ONE // 10 if V1 is not None else None)
    ok = (V1 is not None and Hb.is_simplex(V1) and np.array_equal(V1[0], V0[0]) and Hb.frozen_identities(V1)
          and not np.any((t1 - t0) % 10) and not np.any(V0.T @ v % 7) and reflection_vector([int(x) for x in v[v % 7 != 0]]) is None)
    rk0 = flint.nmod_mat((V0 % 7).tolist(), 7).rank()
    rk1 = flint.nmod_mat((V1 % 7).tolist(), 7).rank() if V1 is not None else -1
    check('a non-reflection step at the start: v on the circle N(y) = 1 with two split points (support 10, pattern '
          f'{p}, type (4, 6, 0)) lies in L_V0; the new V is an integral simplex with the same row 0 and hub = t0 '
          '(mod 10)', ok and TYPE_OF.get(p) == (4, 6, 0),
          f'hub changes on {int((t1 != t0).sum()) if V1 is not None else "?"} entries; 7-rank {rk0} -> {rk1}')
    return v


# ---------------------------------------------------------------- (c) the count on Z v + 7 Z^S
def f98(rho):
    return Fr(rho * (98 - rho), 98)


def violates(x, cS=None):
    """Theorem 10.1's count for the vector x = (x_0; x_rest) (support S) at a frozen-row simplex; cS = c on S \\ 0"""
    a, rest = x[0], x[1:]
    if cS is None:
        cS = [1] * len(rest)
    m = sum(t * t for t in rest)
    dot = sum(ci * t for ci, t in zip(cS, rest))
    if dot % 7:
        return 'c.x != 0 (mod 7)'
    g = dot // 7
    if (m - g) % 2:
        return 'parity'
    e = (-5 * a) % 7
    if Fr(m) - Fr(g * g, 2) < f98((49 * g - 14 * e) % 98):
        return 'bound'
    return None


def lattice_vectors(v, B):
    out = []
    for k in (1, 2, 3):
        opts = [[t for t in range(-14, 15) if t % 7 == (k * vi) % 7 and t * t <= B] for vi in v]

        def rec(i, acc, rem):
            if i == len(v):
                out.append(tuple(acc))
                return
            for t in opts[i]:
                if t * t <= rem:
                    acc.append(t)
                    rec(i + 1, acc, rem - t * t)
                    acc.pop()
        rec(0, [], B)
    return out


def killed(vals, cS=None, B=70):
    for x in lattice_vectors(list(vals), B):
        why = violates(x, cS)
        if why:
            return x, why
    return None


def candidates(t):
    """v = (v_0; others) with v_0 != 0, pattern a rotation of t, sum of others = 0, |v|^2 = 0 (mod 7); others sorted"""
    s = sum(t)
    for tt in rots(t):
        for v0 in range(1, 7):
            for others in itertools.combinations_with_replacement(range(1, 7), s - 1):
                vals = (v0,) + others
                if pattern(vals) == tt and sum(others) % 7 == 0 and sum(x * x for x in vals) % 7 == 0:
                    yield vals


def moment_lp(vals, R=10):
    from scipy.optimize import linprog
    v0, vrest = vals[0], list(vals[1:])
    d, tau = len(vrest), (-5 * vals[0]) % 7
    pts = []
    rng = range(-int(R ** 0.5), int(R ** 0.5) + 1)

    def rec(i, acc, rem, phi):
        if i == d:
            if phi % 7 == tau:
                pts.append(tuple(acc))
            return
        for t in rng:
            if t * t <= rem:
                acc.append(t)
                rec(i + 1, acc, rem - t * t, phi + vrest[i] * t)
                acc.pop()
    rec(0, [], R, 0)
    P = np.array(pts, dtype=float)
    rows, rhs = [np.ones(len(P))], [98]
    for i in range(d):
        rows.append(P[:, i])
        rhs.append(49)
    for i in range(d):
        for k in range(i, d):
            rows.append(P[:, i] * P[:, k])
            rhs.append(49 * (i == k) + 24)
    res = linprog(np.zeros(len(P)), A_eq=np.array(rows), b_eq=np.array(rhs), bounds=(0, None), method='highs')
    return res.status == 0


def part_c(V0, vcirc):
    print('D4(c). Theorem 10.1\'s count on Z v + 7 Z^S (Proposition 15.2)')
    res, surv = {}, {}
    for t in REFLECTION_TYPES + OTHER_TYPES:
        cand = list(candidates(t))
        sv = [vals for vals in cand if killed(vals) is None]
        res[t] = (len(cand), len(sv))
        surv[t] = sv
    ok = all(res[t][1] == 0 for t in REFLECTION_TYPES + [(2, 2, 2)]) and all(res[t][0] > 0 for t in REFLECTION_TYPES
                                                                            if t != (1, 1, 1))
    check('with v_0 != 0, every v of the 8 reflection types and of type (2, 2, 2) fails the count on some vector of '
          'norm <= 70 in Z v + 7 Z^S', ok,
          '; '.join(f'{t}: {res[t][0]} patterns' for t in REFLECTION_TYPES + [(2, 2, 2)]))
    # controls: real vectors of L_V0 pass, with the true column 0 of V0 on S
    c = V0[1:, 0]
    ok = True
    for vec in (vcirc, Hb.two_line_move(Hb.ELS[5], Hb.SQ[1], Hb.NSQ[2], [1, 0] * 6)):
        S = [i for i in range(99) if vec[i] % 7]
        vals = [int(vec[i]) % 7 for i in S]
        if 0 not in S:
            vals = [0] + vals
            cS = [int(c[i - 1]) for i in S]
        else:
            cS = [int(c[i - 1]) for i in S if i != 0]
        ok &= killed(vals, cS) is None
    check('controls: the circle step and a two-line move of the start (v_0 = 0, true column 0 of V0) pass the count', ok)
    for t in OTHER_TYPES[1:]:
        info(f'type {t}: {res[t][0]} patterns with v_0 != 0, {res[t][1]} pass the count, e.g. {surv[t][:2]}')
    try:
        feas = {t: all(moment_lp(vals) for vals in surv[t][:3]) for t in OTHER_TYPES[1:]}
        info('moment LP (98 column slices z_j on S \\ 0 with sum z z^T = 49I + 24J, sum z = 49 1, '
             'v_rest.z_j = -5 v_0 (mod 7), |z_j|^2 <= 10), first 3 survivors of each type, in floating point: '
             f'feasible = {feas}. The local tests do not decide these types.')
    except ImportError:
        info('scipy not available: moment LP skipped')


# ---------------------------------------------------------------- (d) exhaustive low-weight search at the start
def rref_np(A):
    A = A.copy() % 7
    m, n = A.shape
    r, piv = 0, []
    for j in range(n):
        rows = [i for i in range(r, m) if A[i, j]]
        if not rows:
            continue
        i = rows[0]
        A[[r, i]] = A[[i, r]]
        A[r] = A[r] * INV[A[r, j]] % 7
        for k in range(m):
            if k != r and A[k, j]:
                A[k] = (A[k] - A[k, j] * A[r]) % 7
        piv.append(j)
        r += 1
        if r == m:
            break
    return A[:r], piv


def batch_rref(A):
    Bn, m, n = A.shape
    A = A.copy()
    r = np.zeros(Bn, dtype=np.int64)
    pc = np.full((Bn, m), -1, dtype=np.int64)
    ar = np.arange(Bn)
    rowidx = np.arange(m)[None, :]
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
        A[bi, ri, :] = (A[bi, ri, :] * INV[A[bi, ri, j]][:, None]) % 7
        fac = A[bi, :, j].copy()
        fac[np.arange(len(bi)), ri] = 0
        A[bi] = (A[bi] - fac[:, :, None] * A[bi, ri, :][:, None, :]) % 7
        pc[bi, ri] = j
        r[bi] += 1
    return A, r, pc


def search(H, h0, P0=0, P1=7, chunk=100000, combos=None):
    """all 6-subsets S of the other 47 points: dependent {0, 1} u S (low) or a 9th point in the span (hits)"""
    base = np.stack([H[:, P0], H[:, P1], h0])
    Bb, bpiv = rref_np(base)
    if len(bpiv) != 3:
        return None
    nonpiv = [j for j in range(16) if j not in bpiv]

    def proj(u):
        u = u.copy() % 7
        for k, j in enumerate(bpiv):
            u = (u - u[j] * Bb[k]) % 7
        return u[nonpiv]
    Hp = np.stack([proj(H[:, y]) for y in range(49)], axis=1)
    rest = np.array([y for y in range(49) if y not in (P0, P1)], dtype=np.int64)
    if combos is None:
        combos = np.array(list(itertools.combinations(range(47), 6)), dtype=np.int16)
    hits, low = [], []
    for st in range(0, len(combos), chunk):
        cs = rest[combos[st:st + chunk].astype(np.int64)]
        R, r, pc = batch_rref(np.transpose(Hp[:, cs], (1, 2, 0)))
        full = r == 6
        low.extend(tuple(cs[k]) for k in np.nonzero(~full)[0])
        idx = np.nonzero(full)[0]
        R, pc, b = R[idx], pc[idx], len(idx)
        ispiv = np.zeros((b, 13), dtype=bool)
        ispiv[np.arange(b)[:, None], pc] = True
        free = np.nonzero(~ispiv)[1].reshape(b, 7)
        Z = np.zeros((b, 7, 13), dtype=np.int64)
        Z[np.arange(b)[:, None], np.arange(7)[None, :], free] = 1
        for i in range(6):
            Z[np.arange(b)[:, None], np.arange(7)[None, :], pc[:, i][:, None].repeat(7, 1)] = \
                (-R[np.arange(b)[:, None], i, free]) % 7
        inspan = ~(np.einsum('bkn,ny->bky', Z, Hp) % 7).any(axis=1)
        inspan[:, P0] = False
        inspan[:, P1] = False
        inspan[np.arange(b)[:, None], cs[idx]] = False
        hits.extend(tuple(cs[idx[k]]) + (int(y),) for k, y in zip(*np.nonzero(inspan)))
    return hits, low


def solutions(H, h0, T):
    T = sorted(set(T))
    A = flint.nmod_mat([[int(H[i, y]) for y in T] + [int(h0[i])] for i in range(16)], 7)
    X, nul = A.nullspace()
    basis = [[int(X[i, j]) for i in range(len(T) + 1)] for j in range(nul)]
    out = []
    for coefs in itertools.product(range(7), repeat=nul):
        if any(coefs):
            vec = [sum(cf * bb[i] for cf, bb in zip(coefs, basis)) % 7 for i in range(len(T) + 1)]
            s = np.zeros(49, dtype=np.int64)
            for y, val in zip(T, vec[:-1]):
                s[y] = val
            out.append((tuple(s), (-vec[-1]) % 7))
    return out


def is_circle(points):
    nrm = lambda z: (z[0] * z[0] + z[1] * z[1]) % 7  # noqa: E731
    for p in ELS:
        rr = {nrm(((y[0] - p[0]) % 7, (y[1] - p[1]) % 7)) for y in points}
        if len(rr) == 1 and 0 not in rr:
            return True
    return False


def part_de(C):
    print('D4(d). Exhaustive search at the start: weight <= 9 and Qbar s = c 1')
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
    h0 = H @ s1 % 7
    rng = np.random.default_rng(3)
    ok = True
    for _ in range(300):
        s, c = rng.integers(0, 7, 49), int(rng.integers(0, 7))
        ok &= np.array_equal(Qm @ s % 7, c * ONE[:49] % 7) == np.array_equal(H @ s % 7, c * h0 % 7)
    check('Qbar s = c 1 (mod 7) iff H s = c h0, with H the 16 x 49 row-reduced Qbar (300 random tests)', ok and rk == 16)
    t0 = time.time()
    hits, low = search(H, h0)
    sols = {}
    for row in list(hits) + list(low):
        for s, c in solutions(H, h0, [0, 7] + list(row)):
            sols[s] = c
    kept = [(np.array(s), c) for s, c in sols.items() if s[0] and s[7]]
    by = collections.Counter((int((s != 0).sum()), c != 0) for s, c in kept)
    w7 = [s for s, c in kept if int((s != 0).sum()) == 7]
    w8 = [s for s, c in kept if int((s != 0).sum()) == 8]
    line_ok = all(set(np.nonzero(s)[0]) == {IDX[(a, 0)] for a in range(7)} for s in w7)
    circ_ok = all(is_circle([ELS[y] for y in np.nonzero(s)[0]]) for s in w8)
    check('solutions with 0, 1 in the support: 6 of weight 7 (multiples of the line F_7, c != 0) and 42 of weight 8 '
          '(c = 0, supported on circles N(y - p) = r), and none else', by == {(7, True): 6, (8, False): 42}
          and line_ok and circ_ok, f'{dict(by)}; {time.time() - t0:.0f}s')
    check('the dependency counts are those predicted by lines and circles: 10332 nine-point hits = 4305 + 3 * 1722 + '
          '82 * 7 + 41 * 7 and 63 dependent eight-point sets = 42 + 7 + 7 + 7', len(hits) == 10332 and len(low) == 63,
          f'{len(hits)} hits, {len(low)} dependent')
    # planted control: a random weight-9 target through 0 and 1
    sp = np.zeros(49, dtype=np.int64)
    pts = [0, 7] + random.Random(5).sample([y for y in range(49) if y not in (0, 7)], 7)
    for y in pts:
        sp[y] = random.Random(y).randrange(1, 7)
    found = False
    pos = {y: k for k, y in enumerate(y for y in range(49) if y not in (0, 7))}
    own = [sorted(pos[y] for y in c6) for c6 in itertools.combinations(pts[2:], 6)]
    allc = list(itertools.combinations(range(47), 6))
    pick = random.Random(9).sample(range(len(allc)), 200000)
    combos = np.array(own + [allc[i] for i in pick], dtype=np.int16)
    res = search(H, (H @ sp) % 7, combos=combos)
    if res is not None:
        for row in res[0]:
            if set([0, 7] + list(row)) == set(pts):
                found = any(np.array_equal(np.array(s), sp) or np.array_equal(np.array(s), sp * k % 7)
                            for s, c in solutions(H, (H @ sp) % 7, [0, 7] + list(row)) for k in range(1, 7))
                if found:
                    break
    check('planted control: with target H s_p for a random s_p of weight 9 through 0 and 1, the search (on the 7 own '
          '6-subsets among 200000 random ones) finds s_p', found)
    print('D4(e). No 7-neighbour step at the start changes row 0 (Theorem 15.3)')
    match = collections.Counter()
    for s, c in kept:
        if c == 0:
            continue
        a = (5 * c) % 7
        T = [y for y in range(49) if s[y]]
        base = [a] + [int(s[y]) for y in T]
        cfgs = [base]
        for y in T:
            for x in range(1, 7):
                if x != s[y]:
                    cfgs.append([a] + [int(s[z]) for z in T if z != y] + [x, (int(s[y]) - x) % 7])
        for y1, y2 in itertools.combinations(T, 2):
            for x1 in range(1, 7):
                for x2 in range(1, 7):
                    if x1 != s[y1] and x2 != s[y2]:
                        cfgs.append([a] + [int(s[z]) for z in T if z not in (y1, y2)]
                                    + [x1, (int(s[y1]) - x1) % 7, x2, (int(s[y2]) - x2) % 7])
        for x in range(1, 4):
            cfgs.append(base + [x, 7 - x])
        for vals in cfgs:
            if len(vals) <= 10 and pattern(vals) in TYPE_OF:
                match[TYPE_OF[pattern(vals)]] += 1
    check('every v = (a; r1; r2) with a != 0 and support <= 10 in L_V0 comes from a line (weight 7) with at most two '
          'split points or one antisymmetric pair; none of these residue patterns is a type', not match, f'{dict(match)}')
    info('So with Theorem 10.1 (reflection types) every 7-neighbour step at the start has v_0 = 0 and keeps row 0 '
         '(Proposition 15.1). The circles (c = 0) give some non-reflection steps there; steps with v_0 = 0 and '
         'weight-10 s are not classified here.')


def main():
    fast = '--fast' in sys.argv
    t0 = time.time()
    C = D.paley_conference50()
    V0 = D.frey_simplex(C)
    part_a()
    vcirc = part_b(V0)
    part_c(V0, vcirc)
    if not fast:
        part_de(C)
    print(f'{"ALL CHECKS PASS" if not D.FAILS else "FAILED: " + "; ".join(D.FAILS)}  ({time.time() - t0:.0f}s)')
    sys.exit(1 if D.FAILS else 0)


if __name__ == '__main__':
    main()
