"""DESCENT.md Part 3: exact checks for the frozen row of the start.

Every check can fail. Each line ends in PASS or FAIL; the script exits 1 on any FAIL. Lines marked INFO are
observations printed for the record. All decisions are exact: integer matrices, flint ranks mod 7, exact integer
arithmetic for the counting step, and exact syndromes mod 7 in the meet-in-the-middle search. Floats only
propose candidate vectors (LLL bases, a float enumeration), and every proposed vector is checked exactly.

  The 99-world: integer V (99 x 99) with V^T V = 49(I + J), hub t = V1/10. A move is s_r V = V - (14/|r|^2) r u^T,
  u = V^T r/7, for r in Z^99 with |r|^2 in {7, 14} and V^T r = 0 (mod 7). The start V0 is the simplex of
  FREY_SEARCH.md Theorem 4.3 (built on Paley(49)); its row 0 is (0, 5, ..., 5).

  D3. (a) The identities behind Theorem 10.1. If row 0 of V is (0, 5, ..., 5), c is column 0 below row 0 and V' the
          other 98 columns below row 0, then V'^T V' = 49I + 24J, V'1 = 49c, V'V'^T = 49I + 24cc^T, t = (49; 5c).
          Checked at the start and at every state of the walks in (e) and (f).
      (b) The counting step of Theorem 10.1. For a = r_0 in {+-1, +-2, +-3} and |r|^2 in {7, 14}, and for a = 0
          with |r|^2 = 7, no integers k_1, ..., k_98 have the forced sum and sum of squares (exact minimum of
          sum k^2 at a given sum, plus parity). The test allows a = 0 at norm 14 (gamma in {0, +-2, +-4}), and
          a = +-2 at norm 11, where lattice vectors with r_0 = 2 exist (one is exhibited and checked).
      (c) An independent exhaustive search at the start. V0^T mod 7 reduces to the Paley code: r is in L_V0 iff
          Qbar(r1 + r2) = 3 r_0 1 (mod 7). A meet-in-the-middle search over every case with r_0 != 0, and over
          norm 7 with r_0 = 0, finds no move. Each search shape finds a planted vector, and a line control finds
          the lines.
      (d) The two-line family: for each of the 784 pairs of lines of different type through a common point, the
          2^12 vectors 1_S are moves with r.t = 70 (they move the hub). Same-type pairs give no moves.
      (e) Lemma 11.3 (pull-back) along a walk of up-moves: every move found pulls back to a move at the start with
          the same norm and the same r.t; row 0 stays (0, 5, ..., 5) and t = t0 (mod 10).
      (f) Down moves and re-basing: after each in-code (down) move found at the end of the walk, the moves
          found still have r_0 = 0. Re-basing W = s_{v_j} V keeps the code, hence the reflection lattice.
      (g) Proposition 10.3, all integral reflections: writing V^T r = M w (M = N/gcd(N, 2)) gives
          N (100|w|^2 - (sum w)^2) = 4900 gcd(N, 2)^2, and 100|w|^2 - (sum w)^2 >= 99. With the residues of the
          hub (all odd; one entry +-1 mod 5, the others 0) and Theorem 10.1 (no norm 7), only the norms 1, 2, 14
          and 98 remain, and norm 98 gives only re-basings and column swaps.

Usage: python3 -I descent_hub.py          (about 2 minutes; writes nothing, prints the report)
       python3 -I descent_hub.py --fast   (about 20 seconds: skips the q = 3 case of (c) and the walk of (e)-(f))
"""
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
from descent_calibration import check, info  # noqa: E402

n = 99
ONE = np.ones(n, dtype=np.int64)
ROW0 = np.concatenate([[0], 5 * np.ones(98, dtype=np.int64)])
I98 = np.eye(98, dtype=np.int64)

# ---------------------------------------------------------------- F_49 = F_7[i], i^2 = -1; element a + bi has index 7a + b
ELS = [(a, b) for a in range(7) for b in range(7)]
IDX = {e: k for k, e in enumerate(ELS)}


def chi(z):
    m = (z[0] * z[0] + z[1] * z[1]) % 7
    return 0 if m == 0 else (1 if pow(m, 3, 7) == 1 else -1)


def mul(x, y):
    return ((x[0] * y[0] - x[1] * y[1]) % 7, (x[0] * y[1] + x[1] * y[0]) % 7)


def line(p, d):
    return [((p[0] + s * d[0]) % 7, (p[1] + s * d[1]) % 7) for s in range(7)]


DIRS = [(0, 1)] + [(1, k) for k in range(7)]
SQ = [d for d in DIRS if chi(d) == 1]
NSQ = [d for d in DIRS if chi(d) == -1]
I_ONE, I_NSQ = IDX[(1, 0)], IDX[(1, 2)]          # 1 and the non-square 1 + 2i


def two_line_move(p, d1, d2, choice):
    """r = 1_S: the common point p in both blocks, each other point of the two lines in block 1 or 2 by 'choice'"""
    r = np.zeros(n, dtype=np.int64)
    r[1 + IDX[p]] = 1
    r[50 + IDX[p]] = 1
    others = [x for x in line(p, d1) + line(p, d2) if x != p]
    for x, ch in zip(others, choice):
        r[(1 if ch == 0 else 50) + IDX[x]] += 1
    return r


def frozen_identities(V):
    c = V[1:, 0]
    Vp = V[1:, 1:]
    t = V @ ONE // 10
    return (np.array_equal(V[0], ROW0) and np.array_equal(Vp.T @ Vp, 49 * I98 + 24)
            and np.array_equal(Vp @ np.ones(98, dtype=np.int64), 49 * c)
            and np.array_equal(Vp @ Vp.T, 49 * I98 + 24 * np.outer(c, c))
            and np.array_equal(t, np.concatenate([[49], 5 * c])))


def is_simplex(V):
    return np.array_equal(V.T @ V, 49 * (np.eye(n, dtype=np.int64) + 1)) and np.all((V @ ONE) % 10 == 0)


# ---------------------------------------------------------------- (a) and (b)

def part_a(V0):
    print('D3(a). The identities behind Theorem 10.1')
    check('V0^T V0 = 49(I + J), row 0 of V0 is (0, 5, ..., 5), hub (49, 5, ..., 5)',
          is_simplex(V0) and np.array_equal(V0[0], ROW0) and np.array_equal(V0 @ ONE // 10, np.concatenate([[49], 5 * ONE[1:]])))
    check("V'^T V' = 49I + 24J, V'1 = 49c, V'V'^T = 49I + 24cc^T and t = (49; 5c) at V0", frozen_identities(V0))
    # the same identities are forced by the row shape alone: check them on random states with that row
    rng = random.Random(7)
    V = V0.copy()
    ok = True
    for _ in range(3):
        R = D.pair_moves(V)
        V = D.reflect(V, R[rng.randrange(len(R))])
        ok &= is_simplex(V) and frozen_identities(V)
    check('the identities hold again after 3 random moves (row 0 is kept, as Theorem 10.1 says)', ok)


def min_sum_sq(S, N=98):
    """the least value of sum k_j^2 over integers k_1..k_N with sum k_j = S"""
    q, r = divmod(S, N)
    return N * q * q + r * (2 * q + 1)


def counting_allows(a, m, N=98, grange=40):
    """the values of gamma for which integers k_1..k_98 with the forced sum and sum of squares can exist"""
    e = (-5 * a) % 7
    out = []
    for g in range(-grange, grange + 1):
        S = 49 * g - 14 * e
        Qv = m + 24 * g * g + 2 * e * e - 14 * e * g
        if Qv >= min_sum_sq(S, N) and (Qv - S) % 2 == 0:
            out.append(g)
    return out


def part_b(V0, C):
    print('D3(b). The counting step of Theorem 10.1')
    ok = True
    for N in (3, 4, 5):
        for S in range(-9, 10):
            best = min(sum(k * k for k in ks) for ks in itertools.product(range(-5, 6), repeat=N) if sum(ks) == S)
            ok &= best == min_sum_sq(S, N)
    check('min_sum_sq(S, N) = N q^2 + r(2q + 1) (S = qN + r) agrees with brute force for N = 3, 4, 5', ok)
    ok = True
    for e in range(7):
        for g in range(-40, 41):
            S = 49 * g - 14 * e
            for m in range(0, 14):
                Qv = m + 24 * g * g + 2 * e * e - 14 * e * g
                ok &= Fr(Qv) - Fr(S * S, 98) == Fr(m) - Fr(g * g, 2)
    check('sum k^2 - (sum k)^2/98 = m - gamma^2/2 for the forced values, so only |gamma| <= sqrt(2m) < 6 can occur '
          '(the range |gamma| <= 40 below is enough)', ok)
    rows = []
    allfail = True
    for a in (1, -1, 2, -2, 3, -3):
        for N in (7, 14):
            m = N - a * a
            if m < 0:
                continue
            al = counting_allows(a, m)
            allfail &= not al
            rows.append(f'a={a:+d} N={N}: {al or "none"}')
    check('no move has r_0 = a != 0 at any state whose row 0 is (0, 5, ..., 5): for every a in {+-1, +-2, +-3} and '
          'norm 7 or 14 the forced sums are impossible', allfail, '; '.join(rows))
    al0 = {N: counting_allows(0, N) for N in (7, 14)}
    check('for a = 0 the same test excludes norm 7 and allows norm 14 only with gamma in {0, +-2, +-4}: so every move '
          'at such a state has norm 14, r_0 = 0 and k = r.t/7 = 5 gamma in {0, +-10, +-20}',
          al0[7] == [] and al0[14] == [-4, -2, 0, 2, 4], f'norm 7: gamma in {al0[7] or "none"}, norm 14: gamma in {al0[14]}')
    al2 = counting_allows(2, 7)
    # a lattice vector with r_0 = 2 and norm 11: r1 = 1_line (square direction), r2 = 0
    Qm = C[1:, 1:] % 7
    lv = line((0, 0), SQ[0])
    r = np.zeros(n, dtype=np.int64)
    r[0] = 2
    for x in lv:
        r[1 + IDX[x]] = 1
    check('control: the test allows a = 2 at norm 11 (gamma = +-1, with equality), and such vectors exist: '
          'r = (2; 1_line; 0) for a line of square direction lies in L_V0 with |r|^2 = 11',
          al2 == [-1, 1] and int(r @ r) == 11 and np.all((V0.T @ r) % 7 == 0), f'gamma in {al2}')


# ---------------------------------------------------------------- (c) the exhaustive search at the start

class Syndromes:
    """exact syndromes of s in F_7^49 under Qbar, restricted to 16 independent rows (an information set)"""

    def __init__(self, Qm):
        self.Q = Qm
        rows = []
        for i in range(49):
            if flint.nmod_mat([list(map(int, Qm[j])) for j in rows + [i]], 7).rank() == len(rows) + 1:
                rows.append(i)
            if len(rows) == 16:
                break
        self.rows = rows
        self.COLS = Qm[rows].T.astype(np.int64)      # 49 x 16
        self.POW = 7 ** np.arange(16, dtype=np.int64)

    def syn_of_lists(self, A, sign):
        S = np.zeros((A.shape[0], 16), dtype=np.int64)
        for k in range(A.shape[1]):
            S += self.COLS[A[:, k]]
        return (sign * S) % 7

    def syn(self, s):
        return (self.COLS.T @ np.asarray(s, dtype=np.int64)) % 7


def multisets(p, emax, must0=False):
    """all multisets of p indices in 0..48 (as sorted rows), each index at most emax times; must0: contains 0"""
    if p == 0:
        return np.zeros((1, 0), dtype=np.int64)
    out = []
    for comb in itertools.combinations_with_replacement(range(49), p):
        if must0 and comb[0] != 0:
            continue
        if emax < p:
            run, ok = 1, True
            for x, y in zip(comb, comb[1:]):
                run = run + 1 if x == y else 1
                if run > emax:
                    ok = False
                    break
            if not ok:
                continue
        out.append(comb)
    return np.array(out, dtype=np.int64).reshape(-1, p)


def cost(s):
    a = np.abs(np.asarray(s, dtype=np.int64))
    return int(((a * a + 1) // 2).sum())


def vec_of(head, A_row, sa, B_row, sb):
    s = np.array(head, dtype=np.int64).copy()
    for i in A_row:
        s[i] += sa
    for i in B_row:
        s[i] += sb
    return s


def mitm(SY, heads, A, sa, B, sb, target, maxcost, parity, total):
    """all s = h + sa*a + sb*b (h in heads, a a row of A, b a row of B) with syn(s) = target (16 rows),
    cost(s) <= maxcost, cost = parity (mod 2), sum s = total"""
    synA = SY.syn_of_lists(A, sa)
    cB = SY.syn_of_lists(B, sb) @ SY.POW
    order = np.argsort(cB, kind='stable')
    cBs = cB[order]
    found = set()
    for h in heads:
        need = ((np.asarray(target) - SY.syn(h))[None, :] - synA) % 7 @ SY.POW
        lo = np.searchsorted(cBs, need, side='left')
        hi = np.searchsorted(cBs, need, side='right')
        for ia in np.nonzero(hi > lo)[0]:
            for jb in order[lo[ia]:hi[ia]]:
                s = vec_of(h, A[ia], sa, B[jb], sb)
                c = cost(s)
                if c <= maxcost and c % 2 == parity and int(s.sum()) == total:
                    found.add(tuple(s.tolist()))
    return found


def head_vec(pts, sign=-1):
    h = np.zeros(49, dtype=np.int64)
    for p in pts:
        h[p] += sign
    return h


def planted(SY, heads, A, sa, B, sb, rng):
    """a random s* of the search shape; the search with target syn(s*) must return it"""
    h = heads[rng.randrange(len(heads))]
    s = vec_of(h, A[rng.randrange(len(A))], sa, B[rng.randrange(len(B))], sb)
    f = mitm(SY, [h], A, sa, B, sb, SY.syn(s), 10 ** 6, cost(s) % 2, int(s.sum()))
    return tuple(s.tolist()) in f


def part_c(V0, C, fast):
    print('D3(c). Independent exhaustive search at the start (the 50-world reduction)')
    Qm = C[1:, 1:] % 7
    J = np.ones((49, 49), dtype=np.int64)
    # V0^T mod 7 in block form; then r in L_V0 iff sum s = 0 and Qbar s = 3 r_0 1 with s = r1 + r2
    T = V0.T % 7
    blk = (4 * (J - C[1:, 1:])) % 7
    ok = (np.all(T[0, 1:] == 1) and T[0, 0] == 0 and np.all(T[1:, 0] == 5)
          and np.array_equal(T[1:50, 1:50], blk) and np.array_equal(T[1:50, 50:], blk)
          and np.array_equal(T[50:, 1:50], blk) and np.array_equal(T[50:, 50:], blk))
    check('V0^T = [[0, 1, 1], [5, 4(J - Q), 4(J - Q)], [5, 4(J - Q), 4(J - Q)]] (mod 7): so r is in L_V0 iff '
          'sum s = 0 and Qbar s = 3 r_0 1 (mod 7), where s = r1 + r2', ok)
    rk = flint.nmod_mat(Qm.tolist(), 7).rank()
    rk1 = flint.nmod_mat(Qm.tolist() + [[1] * 49], 7).rank()
    R = flint.nmod_mat([list(map(int, Qm[i])) + [1] for i in range(49)], 7).rref()[0]   # solve Qbar s1 = 1
    s1 = [0] * 49
    for i in range(R.nrows()):
        row = [int(R[i, j]) for j in range(50)]
        piv = [j for j in range(49) if row[j]]
        if piv:
            s1[piv[0]] = row[49]
    s1 = np.array(s1, dtype=np.int64)
    check('rank Qbar = 16; the all-ones row lies in its row space, and a solution of Qbar s1 = 1 has sum s1 = 0 '
          '(so Qbar s = c1 already forces sum s = 0)',
          rk == 16 and rk1 == 16 and np.array_equal((Qm @ s1) % 7, np.ones(49, dtype=np.int64)) and int(s1.sum()) % 7 == 0,
          f'sum s1 = {int(s1.sum()) % 7} mod 7')
    # symmetries of Qbar: translations, multiplication by squares preserve it; a non-square negates it
    perm_tr = all(np.array_equal(Qm[np.ix_(p, p)], Qm) for p in
                  ([IDX[((x[0] + b[0]) % 7, (x[1] + b[1]) % 7)] for x in ELS] for b in ELS))
    sq_elems = [z for z in ELS if chi(z) == 1]
    perm_sq = all(np.array_equal(Qm[np.ix_(p, p)], Qm) for p in ([IDX[mul(l, x)] for x in ELS] for l in sq_elems))
    pn = [IDX[mul((1, 2), x)] for x in ELS]
    perm_nsq = np.array_equal(C[1:, 1:][np.ix_(pn, pn)], -C[1:, 1:])
    check('translations and multiplication by squares preserve Q; multiplication by a non-square negates it '
          '(so we may pin a point, and take sum s = +7 below)', perm_tr and perm_sq and perm_nsq)
    # the cost lemma: r1^2 + r2^2 >= ceil((r1 + r2)^2 / 2), with even difference; ceil(s^2/2) = s (mod 2)
    ok = all((x * x + y * y) - ((x + y) ** 2 + 1) // 2 >= 0 and ((x * x + y * y) - ((x + y) ** 2 + 1) // 2) % 2 == 0
             for x in range(-7, 8) for y in range(-7, 8)) and all(((s * s + 1) // 2 - s) % 2 == 0 for s in range(-14, 15))
    check('cost lemma: |r|^2 = r_0^2 + cost(s) + (even number >= 0), cost(s) = sum ceil(s_i^2/2) = sum s (mod 2)', ok)
    SY = Syndromes(Qm)
    rng = random.Random(2027)
    one16 = lambda x0: (-x0 * np.ones(16, dtype=np.int64)) % 7  # noqa: E731
    Z = [np.zeros(49, dtype=np.int64)]
    t0 = time.time()
    # line control: x0 = 1, s >= 0 with entries <= 2, sum 7, cost 7, through 0: the lines of square direction
    A, B = multisets(3, 2, must0=True), multisets(4, 2)
    f = mitm(SY, Z, A, 1, B, 1, one16(1), 7, 1, 7)
    lines = {tuple(int(x in line((0, 0), d)) for x in ELS) for d in SQ}
    check('line control (target -1, as for r_0 = 2): the search over s >= 0 with sum 7, cost 7, through 0 returns '
          'exactly the 4 lines of square direction through 0',
          f == lines and all(np.array_equal((Qm @ np.array(x)) % 7, (-np.ones(49, dtype=np.int64)) % 7) for x in f),
          f'{len(f)} vectors')
    plans = []
    # Case A, norm 7 (r0 = 0): cost odd forces sum s = +-7 and s in {0,1,2}^49 of one sign; take +7, pin 0
    plans.append(('A: r_0 = 0, norm 7', 0, 7, 1, 7, [(Z, A, 1, B, 1)]))
    # Case B (r0 = +-2, x0 = +-1; take r0 = 2): norm 14, cost even <= 10, sum 0; q = sum of negative part
    pl = []
    for q, e in ((1, 1), (2, 2), (3, 3), (4, 3), (5, 2)):
        pl.append((Z, multisets(q, e, must0=True), -1, multisets(q, e), 1))
    plans.append(('B: r_0 = +-2, norm 14', 1, 10, 0, 0, pl))
    # (norm 7 with r0 = +-2 needs odd cost <= 3, impossible; r0 = +-3 needs odd cost <= 5 with 7 | sum s, impossible)
    # Case D (r0 = +-1, x0 = -+3; take r0 = -1): norm 7: cost even <= 6, sum 0
    plans.append(('D: r_0 = +-1, norm 7', 3, 6, 0, 0,
                  [(Z, multisets(q, q, must0=True), -1, multisets(q, q), 1) for q in (1, 2, 3)]))
    # norm 14: cost odd <= 13, sum s = +7 (after the non-square symmetry); q = sum of negative part <= 3
    plans.append(('D: r_0 = +-1, norm 14, q = 0', 3, 13, 1, 7, [(Z, multisets(3, 3, must0=True), 1, multisets(4, 4), 1)]))
    plans.append(('D: r_0 = +-1, norm 14, q = 1', 3, 13, 1, 7, [([head_vec([0])], multisets(4, 4), 1, multisets(4, 4), 1)]))
    plans.append(('D: r_0 = +-1, norm 14, q = 2', 3, 13, 1, 7,
                  [([head_vec(h) for h in ((0, 0), (0, I_ONE), (0, I_NSQ))], multisets(5, 3), 1, multisets(4, 3), 1)]))
    if not fast:
        h3 = [(0, 0, I_ONE), (0, 0, I_NSQ)] + [(0, I_ONE, c) for c in range(49) if c not in (0, I_ONE)] \
            + [(0, I_NSQ, c) for c in range(49) if c not in (0, I_NSQ)]
        A5 = multisets(5, 2)
        plans.append(('D: r_0 = +-1, norm 14, q = 3', 3, 13, 1, 7, [([head_vec(h) for h in h3], A5, 1, A5, 1)]))
    total_found, plants = 0, True
    summary = []
    for name, x0, maxc, par, tot, parts in plans:
        F = set()
        for heads, A_, sa, B_, sb in parts:
            plants &= planted(SY, heads, A_, sa, B_, sb, rng)
            F |= mitm(SY, heads, A_, sa, B_, sb, one16(x0), maxc, par, tot)
        total_found += len(F)
        summary.append(f'{name}: {len(F)}')
    check('every search shape finds a planted vector of its own shape', plants)
    check('no move at the start has r_0 != 0, and none has norm 7 (all cases empty)'
          + ('' if not fast else ' [--fast: q = 3 skipped]'), total_found == 0, '; '.join(summary) + f'; {time.time() - t0:.0f}s')
    info('So every move at the start has norm 14 and r_0 = 0, hence r.t = 5 sum s with sum s in {0, +-14}: '
         'k = r.t/7 is 0 or +-10. This is Theorem 10.1 at V0, found here by a method that does not use it.')


# ---------------------------------------------------------------- (d) the two-line family

def part_d(V0):
    print('D3(d). The two-line family')
    t = V0 @ ONE // 10
    rng = random.Random(4)
    pairs = [(p, d1, d2) for p in ELS for d1 in SQ for d2 in NSQ]
    ok, hubok = True, True
    for p, d1, d2 in pairs:
        for _ in range(2):
            r = two_line_move(p, d1, d2, [rng.randrange(2) for _ in range(12)])
            ok &= int(r @ r) == 14 and bool(np.all((V0.T @ r) % 7 == 0)) and int(r @ t) == 70
            W = D.reflect(V0, r)
            tw = W @ ONE // 10
            hubok &= np.array_equal(tw, t - 10 * r) and int((tw == -5).sum()) == 14 and is_simplex(W)
    check(f'{len(pairs)} pairs (point, square line, non-square line), 2 random block choices each: all are moves '
          'with r.t = 70', ok and len(pairs) == 784)
    check('each reflects to a simplex with hub t - 10r: 14 entries 5 become -5', hubok)
    bad = 0
    for p in ELS:
        for d1, d2 in itertools.chain(itertools.combinations(SQ, 2), itertools.combinations(NSQ, 2)):
            r = two_line_move(p, d1, d2, [rng.randrange(2) for _ in range(12)])
            bad += bool(np.all((V0.T @ r) % 7 == 0))
    check('control: two lines of the same type through a point never give a move (588 pairs)', bad == 0, f'{bad} valid')
    info('784 * 4096 = 3211264 hub-moving moves at the start. They keep row 0, as Theorem 10.1 requires, and move '
         'the hub by multiples of 10.')


# ---------------------------------------------------------------- (e), (f) walks

def reflect_vec(x, r):
    num, den = 2 * int(r @ x), int(r @ r)
    if num % den:
        return None
    return x - (num // den) * r


def pull_back(x, steps):
    for r in reversed(steps):
        x = reflect_vec(x, r)
        if x is None:
            return None
    return x


def is_move(V, r):
    return int(r @ r) in (7, 14) and bool(np.all((V.T @ r) % 7 == 0))


def in_code(V, r):
    return D.rank7(np.column_stack([V % 7, r % 7])) == D.rank7(V)


def part_ef(V0):
    print('D3(e). Lemma 11.3 along a walk of up-moves')
    rng = random.Random(3)
    t0 = V0 @ ONE // 10
    V, steps = V0.copy(), []
    ok_pb, ok_row, ok_rank, ok_id, kvals, counts = True, True, True, True, set(), []
    for step in range(5):
        t = V @ ONE // 10
        R = D.pair_moves(V)
        tl = []
        for _ in range(150):           # two-line moves at the start, carried along the walk
            x = two_line_move(ELS[rng.randrange(49)], rng.choice(SQ), rng.choice(NSQ), [rng.randrange(2) for _ in range(12)])
            for r in steps:
                x = reflect_vec(x, r)
                if x is None:
                    break
            if x is not None and is_move(V, x):
                tl.append(x)
        found = R + tl
        counts.append((len(R), len(tl)))
        for x in found:
            y = pull_back(x, steps)
            ok_pb &= y is not None and is_move(V0, y) and int(y @ y) == int(x @ x) and int(y @ t0) == int(x @ t)
            ok_row &= int(x[0]) == 0
            kvals.add(int(x @ t) // 7)
        ok_id &= frozen_identities(V) and np.array_equal(t % 10, t0 % 10)
        pool = tl if (tl and step % 2 == 0) else R
        rng.shuffle(pool)
        rank = D.rank7(V)
        for x in pool:
            W = D.reflect(V, x)
            if D.rank7(W) == rank + 1:
                V = W
                steps.append(x)
                break
        else:
            ok_rank = False
            break
    check('every move found at each state pulls back through the earlier steps to a move at the start, with the '
          'same norm and the same r.t', ok_pb, f'moves found (LLL pairs, carried two-line) per state: {counts}')
    check('all of them have r_0 = 0; at every state row 0 is (0, 5, ..., 5), the identities of (a) hold, and '
          't = t0 (mod 10)', ok_row and ok_id, f'k = r.t/7 seen: {sorted(kvals)}')
    check('the walk has 5 up-moves (7-rank 16 -> 21), alternating carried two-line moves and LLL moves',
          ok_rank and D.rank7(V) == 21 and len(steps) == 5)
    print('D3(f). Down moves and re-basing')
    ok_end = frozen_identities(V)
    B = D.lattice_from_code(D.code_basis(V), n)
    cand = D.float_short_vectors(B, 14, norms=(7, 14), node_limit=400000)
    for i in range(len(steps)):        # the undo of each step, carried to the end of the walk
        x = -steps[i]
        for r in steps[i + 1:]:
            x = reflect_vec(x, r)
        cand.append(x)
    downs = {}
    for x in cand:
        if is_move(V, x) and in_code(V, x):
            downs[D.canon(x)] = np.array(D.canon(x), dtype=np.int64)
    downs = list(downs.values())
    ok_down, ok_r0, nmoves, nst = True, True, [], 0
    for x in downs:
        W = D.reflect(V, x)
        ok_down &= D.rank7(W) == 20 and is_simplex(W) and frozen_identities(W) and ok_end
        R = D.pair_moves(W)
        nmoves.append(len(R))
        ok_r0 &= all(int(r[0]) == 0 for r in R)
        nst += 1
    check('the in-code moves found at the end of the walk lower the 7-rank to 20 and keep row 0 and the identities',
          ok_down and nst >= 5, f'{nst} in-code moves (the undo of each step among them)')
    check('at each state reached by a down move, every move found has r_0 = 0', ok_r0, f'moves found: {nmoves}')
    j = 7
    W = V0 - np.outer(V0[:, j], np.eye(n, dtype=np.int64)[j] + 1)
    check('re-basing W = s_{v_j} V0 (j = 7) is a simplex with the same code mod 7 (so L_W = L_V0); its row 0 is '
          '(-5 at columns 0 and j, 0 elsewhere)', is_simplex(W) and D.code_basis(W) == D.code_basis(V0)
          and sorted(np.nonzero(W[0])[0].tolist()) == [0, j] and set(W[0][np.nonzero(W[0])[0]].tolist()) == {-5})


def part_g(V0):
    print('D3(g). All integral reflections (Proposition 10.3)')
    t = V0 @ ONE // 10
    ok = True
    rng = random.Random(11)
    samples = [(two_line_move(ELS[rng.randrange(49)], rng.choice(SQ), rng.choice(NSQ), [rng.randrange(2) for _ in range(12)]), 14)
               for _ in range(20)] + [(V0[:, j].copy(), 98) for j in (0, 5, 77)] + [(V0[:, 3] - V0[:, 9], 98)]
    for r, N in samples:
        g = 2 if N % 2 == 0 else 1
        M = N // g
        w = V0.T @ r
        ok &= bool(np.all(w % M == 0)) and int(r @ r) == N
        w = w // M
        Dw = 100 * int(w @ w) - int(w.sum()) ** 2
        ok &= N * Dw == 4900 * g * g and Dw >= 99
    check('N (100|w|^2 - (sum w)^2) = 4900 gcd(N, 2)^2 with w = V^T r / M, on moves (N = 14), re-basings and a column '
          'swap (N = 98)', ok)
    ok = True
    for size in range(1, 6):
        for w in itertools.product(range(-3, 4), repeat=size):
            if any(w):
                ok &= 100 * sum(x * x for x in w) - sum(w) ** 2 >= 99
    check('100|w|^2 - (sum w)^2 >= 99 for every nonzero w with at most 5 nonzero entries in [-3, 3] (the proof: Cauchy-'
          'Schwarz when |w|^2 >= 100, and |sum w| <= |w|^2 otherwise)', ok)
    sq100 = {(x * x) % 100 for x in range(100)}
    surv = []
    for N in range(1, 400):
        g = 2 if N % 2 == 0 else 1
        if (4900 * g * g) % N:
            continue
        Dv = 4900 * g * g // N
        if Dv < 99 or (-Dv) % 100 not in sq100:
            continue
        if N % 4 == 0:                         # M even: r = t = 1 (mod 2), all 99 entries odd, |r|^2 = 99 = 3 (mod 8)
            continue
        surv.append(N)
    rank2 = flint.nmod_mat([[int(x) % 2 for x in row] for row in V0.tolist()], 2).rank()
    rank5 = flint.nmod_mat([[int(x) % 5 for x in row] for row in V0.tolist()], 5).rank()
    check('rank of V0 is 98 mod 2 and mod 5, and V0^T t = 490 1: the kernel of V0^T is spanned by t mod 2 (all odd) '
          'and mod 5 (t = -e_0)', rank2 == 98 and rank5 == 98 and np.array_equal(V0.T @ t, 490 * ONE)
          and np.all(t % 2 == 1) and np.array_equal(t % 5, np.concatenate([[4], np.zeros(98, dtype=np.int64)])))
    check('only N in {1, 2, 7, 14, 25, 49, 98} pass the bound, the square test mod 100 and the parity test mod 8',
          surv == [1, 2, 7, 14, 25, 49, 98], f'{surv}')
    no25 = not any((r0 % 5) and r0 * r0 + 25 * y2 == 25 for r0 in range(-5, 6) for y2 in range(0, 2))

    def possible(extra, j):                  # some w in Z^99 with sum w = 10j and |w|^2 = extra + j^2
        n2 = extra + j * j                   # needs |w|^2 >= min_sum_sq and |w|^2 = sum w (mod 2)
        return n2 >= min_sum_sq(10 * j, 99) and (n2 - 10 * j) % 2 == 0
    j49 = [j for j in range(-200, 201) if possible(1, j)]
    j98 = [j for j in range(-200, 201) if possible(2, j)]
    check('N = 25: r = (r_0; 5y) with r_0 != 0 (mod 5) cannot have norm 25. N = 49: no w has sum 10j and |w|^2 = 1 + j^2 '
          '(j even fails parity, j odd fails the bound). N = 98: |w|^2 = 2 + j^2 with sum 10j forces j in {0, +-10}, that '
          'is w = +-(e_a - e_b) (column swap) or +-(1 + e_a) (re-basing). For |j| > 200, |w|^2 >= 100 j^2 / 99 rules '
          'both out', no25 and j49 == [] and j98 == [-10, 0, 10] and min_sum_sq(100, 99) == 102,
          f'j for N = 49: {j49}, j for N = 98: {j98}')
    info('So at every simplex reachable from V0 (the residues of t mod 10 are kept by moves, re-basing and signed '
         'permutations) the integral reflections are signed permutations (N = 1, 2), the moves (N = 14) and '
         're-basings and column swaps (N = 98). Corollary 10.2 holds for walks by all integral reflections.')


def main():
    fast = '--fast' in sys.argv
    t0 = time.time()
    C = D.paley_conference50()
    V0 = D.frey_simplex(C)
    part_a(V0)
    part_b(V0, C)
    part_c(V0, C, fast)
    part_d(V0)
    part_g(V0)
    if not fast:
        part_ef(V0)
    print(f'{"ALL CHECKS PASS" if not D.FAILS else "FAILED: " + "; ".join(D.FAILS)}  ({time.time() - t0:.0f}s)')
    sys.exit(1 if D.FAILS else 0)


if __name__ == '__main__':
    main()
