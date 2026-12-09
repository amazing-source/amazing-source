"""D10: starts without a frozen row (DESCENT.md Part 9).

Every check can fail; each line ends in PASS or FAIL and the script exits 1 on any FAIL. INFO lines are
observations.

(a) The net construction. The 99 coordinates split as 1 + 49 + 49, with the 49 indexed by AG(2, 7). Each 49 x 49 block
    lies in span{J, N_c}, where N_c is the line-direction matrix of direction c. There is one signed 2 x 2 permutation
    sigma_c per direction and a trivial block N0'. The construction reproduces the start V0 of FREY_SEARCH.md
    Theorem 4.3 exactly. It also gives V1, an integer simplex with no frozen row: hub (35; 5 1; 7 1), excess 2982,
    7-rank 32.
(b) Lemma 41.1 and Theorem 41.2, on the integral reflections of an arbitrary simplex.
    - t is odd in every entry.
    - The filters leave N = |r|^2 in {1, 2, 7, 14, 49, 98}.
    - N = 7 and N = 49 have no solution.
    - N = 14 forces sum w = 10 m with m in {0, +-10, +-20, +-30}.
    - N = 98 gives the column swaps and the re-basings.
    Every move found at V0, at V1 and along a walk from V1 has t.r in 70 Z and keeps t mod 10.
(c) Census of the net family. There are 48 trivial blocks N0', each compatible with some sign pattern.
    - 16 give the frozen hub (+-49; +-5; +-5); 32 give the hub (+-35; +-5; +-7) or (+-35; +-7; +-5).
    - The sign patterns that are constant on the square and on the non-square directions (the I, J, Q family)
      realize only the frozen hub.
(d) Theorem 42.1 (1 + 49 + 49 with a regular group of order 49). Over F7, a 2 x 2 matrix C with C^T C = 0 is 0
    (exhaustive). Given that, the arithmetic of the proof leaves exactly the two hub types of (c).
(e) Proposition 43.2: no simplex has a group of order 99 acting regularly on its coordinates. The search uses
    character values and integrality, by meet in the middle, for Z/99 and for Z/3 x Z/3 x Z/11. Controls:
    - the inverse transform by Galois orbits is exact;
    - the same searches with the data of 7I (all characters of absolute value 7) find 7I, and every group matrix
      they return is a weighing matrix W^T W = 49 I (81 on Z/99, 729 on Z/3 x Z/3 x Z/11; most are not 7I).
(f) Lemma 43.1 on V0 and V1. The translations of AG(2, 7) act on the coordinates without signs, and each fixes
    exactly one more vertex than it fixes coordinates.
(g) Experiments.
    - Control at V0: the step finder (Lee-Brickell with p = 3 over C_V-perp) finds (2,2,2) and (4,6,0) steps.
    - At V1 it finds no 7-neighbour step of support <= 10.
    - A reflection walk from V1 keeps the hub mod 10 and row 0, and its excess stalls.

Usage: python3 -I descent_unfrozen.py          (about 2.5 minutes; prints the report)
       python3 -I descent_unfrozen.py --fast   (about 1 minute: fewer search rounds, a shorter walk)
       python3 -I descent_unfrozen.py walk SEED NSTEPS   (a reflection walk from V1, a line per simplex; DESCENT.md
                                                         section 44 uses seed 1 with 40 steps)
"""
import collections
import itertools
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import descent_calibration as D  # noqa: E402
import descent_depth2 as M  # noqa: E402
import descent_hub as Hb  # noqa: E402
import descent_long as DL  # noqa: E402
import descent_steps as St  # noqa: E402
from descent_calibration import check, info  # noqa: E402

ONE = np.ones(99, dtype=np.int64)
I99 = np.eye(99, dtype=np.int64)
I49, J49 = np.eye(49, dtype=np.int64), np.ones((49, 49), dtype=np.int64)
ELS, IDX = Hb.ELS, Hb.IDX                      # (a, b) = a + b i in F_49 = F_7[i], index 7a + b
DIRS = [(0, 1)] + [(1, k) for k in range(7)]
SIG = [np.array(m, dtype=np.int64) for m in ([[1, 0], [0, 1]], [[1, 0], [0, -1]], [[-1, 0], [0, 1]],
                                             [[-1, 0], [0, -1]], [[0, 1], [1, 0]], [[0, 1], [-1, 0]],
                                             [[0, -1], [1, 0]], [[0, -1], [-1, 0]])]


# ---------------------------------------------------------------- (a) the net construction
def line_matrix(d):
    """N[x, y] = 1 iff y - x lies on the line through 0 with direction d"""
    line = {((s * d[0]) % 7, (s * d[1]) % 7) for s in range(7)}
    N = np.zeros((49, 49), dtype=np.int64)
    for i, x in enumerate(ELS):
        for j, y in enumerate(ELS):
            if ((y[0] - x[0]) % 7, (y[1] - x[1]) % 7) in line:
                N[i, j] = 1
    return N


NC = [line_matrix(d) for d in DIRS]


def build(N0, sig):
    """the net simplex with trivial block N0 (3 x 3) and sign patterns sig (8 signed 2 x 2 permutations); None if the
    sign patterns are not compatible with N0 (sum sigma_c = lower right block of N0 mod 7)"""
    N0 = np.asarray(N0, dtype=np.int64)
    K = N0[1:, 1:] - sum(np.asarray(s, dtype=np.int64) for s in sig)
    if np.any(K % 7):
        return None
    K //= 7
    V = np.zeros((99, 99), dtype=np.int64)
    V[0, 0] = 7 * N0[0, 0]
    V[0, 1:50], V[0, 50:] = N0[0, 1], N0[0, 2]
    V[1:50, 0], V[50:, 0] = N0[1, 0], N0[2, 0]
    for i in range(2):
        for j in range(2):
            V[1 + 49 * i:50 + 49 * i, 1 + 49 * j:50 + 49 * j] = K[i, j] * J49 + sum(int(sig[c][i][j]) * NC[c]
                                                                                    for c in range(8))
    return V


def is_simplex(V):
    return np.array_equal(V.T @ V, 49 * (I99 + 1)) and not np.any((V @ ONE) % 10)


def hub(V):
    return V @ ONE // 10


def hub10(t):
    """the multiset of the hub entries mod 10 up to sign: (n1, n3, n5) = numbers of entries = +-1, +-3, 5 mod 10"""
    c = collections.Counter(int(min(x % 10, (-x) % 10)) for x in t)
    return (c[1], c[3], c[5])


def V0_start():
    return D.frey_simplex(D.paley_conference50())


def V0_net():
    """the start in net form: sigma_c = I on the non-square directions, [[0, -1], [-1, 0]] on the square ones"""
    sq = [[0, -1], [-1, 0]]
    return build([[0, 5, 5], [1, 4, 3], [1, 3, 4]], [[[1, 0], [0, 1]] if Hb.chi(d) == -1 else sq for d in DIRS])


def V1_start():
    diag = [[[-1, 0], [0, -1]]] * 3 + [[[-1, 0], [0, 1]]]
    anti = [[[0, 1], [-1, 0]]] * 3 + [[[0, 1], [1, 0]]]
    return build([[1, 4, 3], [1, 3, 4], [0, 5, 5]], diag + anti)


def part_a():
    V0 = V0_start()
    check('D10(a) the net construction reproduces the start V0 exactly', np.array_equal(V0_net(), V0))
    V1 = V1_start()
    t = hub(V1)
    check('D10(a) V1 is an integer simplex: V1^T V1 = 49 (I + J)', V1 is not None and is_simplex(V1))
    check('D10(a) V1 has hub (35; 5 1; 7 1), excess 2982, 7-rank 32',
          int(t[0]) == 35 and set(t[1:50].tolist()) == {5} and set(t[50:].tolist()) == {7}
          and D.excess(V1) == 2982 and D.rank7(V1) == 32,
          f'row 0 = ({V1[0, 0]}, {V1[0, 1]} 1, {V1[0, 50]} 1), entries {sorted(set(V1.flatten().tolist()))}')
    frz0 = [j for j in range(99) if not np.any(V0[j] % 5)]
    frz1 = [j for j in range(99) if not np.any(V1[j] % 5)]
    check('D10(a) V0 has exactly one row = 0 (mod 5) and V1 has none (no frozen row, Lemma 18.1)',
          frz0 == [0] and frz1 == [], f'V0 hub classes (n1, n3, n5) = {hub10(hub(V0))}, V1: {hub10(t)}')
    info(f'excess: V0 {D.excess(V0)}, V1 {D.excess(V1)}; 7-rank: V0 {D.rank7(V0)}, V1 {D.rank7(V1)}')
    return V0, V1


# ---------------------------------------------------------------- (b) integral reflections of any simplex
def minsq(s, n=99):
    """least sum of squares of n integers with sum s"""
    q, r = divmod(abs(s), n)
    return (n - r) * q * q + r * (q + 1) ** 2


def reflection_table():
    """all N = |r|^2 (r primitive) passing the filters of Theorem 41.2, and for N > 2 every (sum w, |w|^2) with
    N D = 4900 g^2, D = 100 |w|^2 - (sum w)^2, |w|^2 >= minsq(sum w) and |w|^2 = sum w (mod 2)"""
    out = {}
    for N in range(1, 4 * 4900 + 1):
        g = 2 if N % 2 == 0 else 1
        if (4900 * g * g) % N:
            continue
        Dv = 4900 * g * g // N
        if Dv < 99 or N % 4 == 0 or N % 5 == 0:
            continue
        sols = []
        smax = math.isqrt(99 * Dv) + 1
        for s in range(-smax, smax + 1):
            if (Dv + s * s) % 100:
                continue
            w2 = (Dv + s * s) // 100
            if (w2 - s) % 2 == 0 and w2 >= minsq(s):
                sols.append((s, w2))
        out[N] = sols
    return out


def part_b(V0, V1):
    tab = reflection_table()
    check('D10(b) Theorem 41.2: the filters leave exactly N in {1, 2, 7, 14, 49, 98}', sorted(tab) == [1, 2, 7, 14, 49, 98])
    check('D10(b) N = 7 and N = 49: no solution (no move of norm 7, no reflection of norm 49)',
          tab[7] == [] and tab[49] == [])
    m14 = sorted({s // 10 for s, w2 in tab[14]})
    check('D10(b) N = 14: sum w = 10 m and |w|^2 = 14 + m^2 with m in {0, +-10, +-20, +-30} only',
          all(s % 10 == 0 and w2 == 14 + (s // 10) ** 2 for s, w2 in tab[14]) and m14 == [-30, -20, -10, 0, 10, 20, 30])
    check('D10(b) N = 98: only (sum w, |w|^2) = (0, 2) and (+-100, 102): column swaps and re-basings',
          sorted(tab[98]) == [(-100, 102), (0, 2), (100, 102)])
    # the identification of N = 98 at V1: r = v_a - v_b swaps two columns, r = v_a re-bases at a
    a, b = 3, 70
    r = V1[:, a] - V1[:, b]
    W = V1 - np.outer(r, (V1.T @ r)) * 2 // 98
    sw = V1.copy()
    sw[:, [a, b]] = V1[:, [b, a]]
    r2 = V1[:, a]
    W2 = V1 - np.outer(r2, (V1.T @ r2)) * 2 // 98
    reb = V1 - V1[:, [a]]
    reb[:, a] = -V1[:, a]
    check('D10(b) at V1: s_r with r = v_a - v_b swaps columns a and b; r = v_a re-bases at a (t -> t - 10 v_a)',
          np.array_equal(W, sw) and np.array_equal(W2, reb) and np.array_equal(hub(W2), hub(V1) - 10 * V1[:, a]))
    for name, V in (('V0', V0), ('V1', V1)):
        t = hub(V)
        R = D.pair_moves(V)
        ok = len(R) > 0 and all(int(r @ r) == 14 and int(t @ r) % 70 == 0 and
                                not np.any((hub(D.reflect(V, r)) - t) % 10) for r in R)
        check(f'D10(b) every quick move at {name} has norm 14, t.r in 70 Z and keeps t mod 10', ok,
              f'{len(R)} moves, t.r values {sorted({int(t @ r) for r in R})}')
    check('D10(b) Lemma 41.1: t is odd in every entry (V0, V1)', bool(np.all(hub(V0) % 2) and np.all(hub(V1) % 2)))


# ---------------------------------------------------------------- (c) census of the net family
def trivial_blocks():
    G = np.array([[2, 7, 7], [7, 50, 49], [7, 49, 50]])

    def vecs(n2):
        r = math.isqrt(n2) + 1
        return [np.array(v) for v in itertools.product(range(-r, r + 1), repeat=3) if sum(x * x for x in v) == n2]
    c0s, c1s = vecs(2), vecs(50)
    out = []
    for c0 in c0s:
        for c1 in c1s:
            if c0 @ c1 != 7:
                continue
            for c2 in c1s:
                if c0 @ c2 == 7 and c1 @ c2 == 49:
                    N0 = np.array([c0, c1, c2]).T
                    assert np.array_equal(N0.T @ N0, G)
                    out.append(N0)
    return out


def hub_of(N0):
    """(t0, tau1, tau2) of the net simplex with trivial block N0: w = N0 (1, 7, 7), t0 = 7 w0/10, tau = w/10"""
    w = N0 @ np.array([1, 7, 7])
    return (7 * int(w[0]) // 10, int(w[1]) // 10, int(w[2]) // 10)


def part_c(rng, fast):
    blocks = trivial_blocks()
    sums = {}
    for ms in itertools.combinations_with_replacement(range(8), 8):
        s = sum(SIG[i] for i in ms)
        sums.setdefault(tuple(s.flatten()), ms)
    types = collections.Counter()
    compat = {}
    for N0 in blocks:
        ok = [s for s in sums if not np.any((np.array(s).reshape(2, 2) - N0[1:, 1:]) % 7)]
        h = tuple(abs(x) for x in hub_of(N0))
        types[(h, bool(ok))] += 1
        if ok:
            compat[tuple(N0.flatten())] = [sums[s] for s in ok]
    frozen = sum(v for (h, ok), v in types.items() if ok and h == (49, 5, 5))
    unfrozen = sum(v for (h, ok), v in types.items() if ok and h in ((35, 5, 7), (35, 7, 5)))
    check('D10(c) 48 trivial blocks N0\' (N0\'^T N0\' = I + (1,7,7)(1,7,7)^T), all compatible with some sign pattern: '
          '16 with hub (+-49; +-5; +-5), 32 with hub (+-35; +-5; +-7) or (+-35; +-7; +-5)',
          len(blocks) == 48 and len(compat) == 48 and frozen == 16 and unfrozen == 32,
          ', '.join(f'{h}: {v}' for (h, ok), v in sorted(types.items())))
    ijq = collections.Counter()
    for key in compat:
        N0 = np.array(key).reshape(3, 3)
        good = any(not np.any((4 * SIG[i] + 4 * SIG[j] - N0[1:, 1:]) % 7) for i in range(8) for j in range(8))
        ijq[(tuple(abs(x) for x in hub_of(N0)), good)] += 1
    check('D10(c) the I, J, Q family (sigma constant on the square and on the non-square directions) realizes only '
          'the frozen hub', all(h == (49, 5, 5) for (h, good), v in ijq.items() if good) and
          any(good for (h, good) in ijq), ', '.join(f'{h} {"realizable" if g else "not"}: {v}' for (h, g), v in sorted(ijq.items())))
    # random members of every compatible block: integer simplices with the predicted hub, block sums divisible by 7
    per = 1 if fast else 3
    nb = 0
    ok = True
    for key, mss in sorted(compat.items()):
        N0 = np.array(key).reshape(3, 3)
        for _ in range(per):
            ms = list(mss[rng.integers(len(mss))])
            rng.shuffle(ms)
            V = build(N0, [SIG[i] for i in ms])
            t = hub(V)
            bs = [V[1 + 49 * i, 1 + 49 * j:50 + 49 * j].sum() for i in range(2) for j in range(2)]
            ok &= V is not None and is_simplex(V) and (int(t[0]), int(t[1]), int(t[98])) == hub_of(N0) and \
                all(x % 7 == 0 for x in bs)
            nb += 1
    check('D10(c) random members of all 48 blocks are integer simplices with the predicted hub and block row sums '
          'divisible by 7', ok, f'{nb} simplices')
    return compat


# ---------------------------------------------------------------- (d) Theorem 42.1, the arithmetic
def part_d():
    iso = [c for c in itertools.product(range(7), repeat=4)
           if not np.any((np.array(c).reshape(2, 2).T @ np.array(c).reshape(2, 2)) % 7)]
    check('D10(d) over F7, C^T C = 0 for a 2 x 2 matrix C only when C = 0 (all 2401 matrices)', iso == [(0, 0, 0, 0)])
    surv = set()
    for a in range(-10, 11):
        for d in range(-2, 3):
            for e in range(-2, 3):
                if a * a + 49 * (d * d + e * e) != 98:
                    continue
                for j in range(-9, 10, 2):
                    for t1 in range(-9, 10, 2):
                        for t2 in range(-9, 10, 2):
                            if j * j + t1 * t1 + t2 * t2 != 99:
                                continue
                            if (d - 3 * t1) % 7 or (e - 3 * t2) % 7:
                                continue
                            if (70 * j - a) % 49:          # t0 = 7j = (a + 49 (b + c))/10 with b + c an integer
                                continue
                            surv.add((abs(7 * j), abs(t1), abs(t2)))
    check('D10(d) Theorem 42.1: a in {0, +-7}, d = 3 tau (mod 7), t0 = 7j with j^2 + tau1^2 + tau2^2 = 99 leave exactly '
          'the hubs (49; 5, 5) and (35; 5, 7), (35; 7, 5) up to signs', surv == {(49, 5, 5), (35, 5, 7), (35, 7, 5)},
          f'{sorted(surv)}')


# ---------------------------------------------------------------- (e) no regular group of order 99
def mobius(n):
    res, p = 1, 2
    while p * p <= n:
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            res = -res
        p += 1
    return -res if n > 1 else res


def totient(n):
    return sum(1 for k in range(1, n + 1) if math.gcd(k, n) == 1)


def ram(d, e):
    """Ramanujan sum c_d(e) = Tr_{Q(zeta_d)/Q}(zeta_d^e)"""
    e %= d
    q = d // math.gcd(d, e) if e else 1
    return mobius(q) * totient(d) // totient(q)


def trace_options(d, args):
    """Tr(X zeta_d^(-arg)) for X in {s zeta_d^m pi0^2, s zeta_d^m pibar0^2, 7 s zeta_d^m}, pi0^2 = 5 + 8 w,
    w = zeta_d^(d/3) (for d = 3 | d), over the list args; returns [(key, vector)]"""
    out = []
    for s in (1, -1):
        for m in range(d):
            for base in ('p', 'pb', '7'):
                if base == '7':
                    v = [7 * s * ram(d, m - x) for x in args]
                else:
                    sh = d // 3 if base == 'p' else 2 * d // 3
                    v = [s * (5 * ram(d, m - x) + 8 * ram(d, m - x + sh)) for x in args]
                out.append(((s, m, base), np.array(v, dtype=np.int64)))
    return out


def search_z99(triv, x11):
    """integer a on Z/99 with chi(a) = triv (trivial), x11 (all characters of order 11, normalized), and
    chi(a) in {u pi0^2, u pibar0^2, 7u} for the characters of order 3, 9, 33, 99; returns the list of solutions a"""
    g = list(range(99))
    T11 = np.array([x11 * ram(11, -x) for x in g], dtype=np.int64)
    O3, O9, O33, O99 = (trace_options(d, g) for d in (3, 9, 33, 99))
    left = collections.defaultdict(list)
    for (k3, v3), (k9, v9) in itertools.product(O3, O9):
        left[((triv + T11 + v3 + v9) % 99).tobytes()].append(v3 + v9)
    R99 = np.array([v for k, v in O99])
    sols = []
    for k33, v33 in O33:
        Rs = (-(v33[None, :] + R99)) % 99
        for idx in range(len(R99)):
            hit = left.get(Rs[idx].tobytes())
            if hit:
                for vl in hit:
                    tot = triv + T11 + vl + v33 + R99[idx]
                    assert not np.any(tot % 99)
                    sols.append(tot // 99)
    return sols


def search_z3311(triv, x11):
    """the same for Z/3 x Z/3 x Z/11; a is a function on (x, h) in F_3^2 x Z/11, a 9 x 11 array"""
    lines = [(1, 0), (0, 1), (1, 1), (1, 2)]
    pts = [(x, y) for x in range(3) for y in range(3)]
    O3 = trace_options(3, [0, 1, 2])
    args33 = [11 * u + 3 * h for u in range(3) for h in range(11)]
    O33 = trace_options(33, args33)
    G = []
    for (k3, w), (k33, f) in itertools.product(O3, O33):
        tab = w[:, None] + f.reshape(3, 11)
        if not np.any((tab - tab[0:1, :]) % 11):           # mod 11 the table cannot depend on u (Fourier on F_3^2)
            G.append(tab)
    base = np.array([[triv + x11 * ram(11, -h) for h in range(11)] for _ in pts], dtype=np.int64)
    if np.any(base % 11):
        return None, len(G)

    def spread(tab, L):
        al = lines[L]
        return np.array([tab[(al[0] * x + al[1] * y) % 3] for (x, y) in pts])
    S = [[spread(tab, L) for tab in G] for L in range(4)]
    left = collections.defaultdict(list)
    for A, B in itertools.product(S[0], S[1]):
        left[((base + A + B) % 99).tobytes()].append(A + B)
    sols = []
    for C, Dd in itertools.product(S[2], S[3]):
        hit = left.get(((-(C + Dd)) % 99).tobytes())
        if hit:
            for AB in hit:
                tot = base + AB + C + Dd
                assert not np.any(tot % 99)
                sols.append(tot // 99)
    return sols, len(G)


def circ_z99(a):
    """the group matrix of a on Z/99: W[g, h] = a[h - g]"""
    return np.array([[a[(h - g) % 99] for h in range(99)] for g in range(99)], dtype=np.int64)


def circ_z3311(a):
    """the group matrix of a (9 x 11 array on F_3^2 x Z/11, points in the order (x, y) = (0,0), (0,1), ...)"""
    els = [(x, y, h) for x in range(3) for y in range(3) for h in range(11)]
    W = np.zeros((99, 99), dtype=np.int64)
    for i, (x1, y1, h1) in enumerate(els):
        for j, (x2, y2, h2) in enumerate(els):
            W[i, j] = a[3 * ((x2 - x1) % 3) + (y2 - y1) % 3, (h2 - h1) % 11]
    return W


def part_e(rng):
    # control 1: inverse transform by Galois orbits, exact up to rounding of complex floats, on a random a
    a = rng.integers(-3, 4, 99)
    z = np.exp(2j * np.pi / 99)
    gg = np.arange(99)
    rec = np.zeros(99, dtype=complex)
    for d in (1, 3, 9, 11, 33, 99):
        for k in [k for k in range(d) if math.gcd(k, d) == 1] if d > 1 else [0]:
            j = (99 // d * k) % 99
            rec += np.sum(a * z ** (j * gg)) * z ** (-j * gg)
    check('D10(e) control: the inverse transform by Galois orbits reproduces 99 a on Z/99', np.allclose(rec, 99 * a))
    # control 2: with the data of 7I (trivial character 7, order-11 characters 7) the searches return group matrices
    # W with W^T W = 49 I (checked exactly), among them 7I itself
    c99 = search_z99(7, 7)
    ok99 = any(s[0] == 7 and np.sum(np.abs(s)) == 7 for s in c99) and all(
        np.array_equal(circ_z99(s).T @ circ_z99(s), 49 * I99) for s in c99)
    c3311, n3311 = search_z3311(7, 7)
    ok3311 = c3311 is not None and any(s[0, 0] == 7 and np.sum(np.abs(s)) == 7 for s in c3311) and all(
        np.array_equal(circ_z3311(s).T @ circ_z3311(s), 49 * I99) for s in c3311)
    check('D10(e) control: with the data of 7I both searches find 7I, and every group matrix they return has '
          'W^T W = 49 I exactly', ok99 and ok3311,
          f'group weighing matrices of weight 49 found: Z/99 {len(c99)}, Z3xZ3xZ11 '
          f'{len(c3311) if c3311 is not None else None}')
    s99 = search_z99(70, -7)
    s3311, n = search_z3311(70, -7)
    check('D10(e) Proposition 43.2: no integer a with chi(a) = 70, -7 (order 11) and |chi(a)|^2 = 49 otherwise, on '
          'Z/99 or on Z/3 x Z/3 x Z/11', len(s99) == 0 and s3311 == [],
          f'Z/99: 972 x 117612 combinations; Z3xZ3xZ11: {n} tables per line after the mod-11 test')


# ---------------------------------------------------------------- (f) Lemma 43.1 on V0 and V1
def translation_symmetry(V, y):
    """the coordinate permutation of the translation by y (row 0 fixed); returns (vertex permutation or None,
    number of fixed coordinates, number of fixed vertices)"""
    perm = np.arange(99)
    for blk in (1, 50):
        for k, x in enumerate(ELS):
            perm[blk + k] = blk + IDX[((x[0] + y[0]) % 7, (x[1] + y[1]) % 7)]
    verts = [np.zeros(99, dtype=np.int64)] + [V[:, k] for k in range(99)]
    key = {tuple(v.tolist()): i for i, v in enumerate(verts)}
    img = []
    for v in verts:
        w = np.zeros(99, dtype=np.int64)
        w[perm] = v                    # (D v)[perm[i]] = v[i]
        img.append(key.get(tuple(w.tolist())))
    if any(i is None for i in img):
        return None, None, None
    return img, int(np.sum(perm == np.arange(99))), sum(1 for i, j in enumerate(img) if i == j)


def part_f(V0, V1):
    ok, n = True, 0
    for V in (V0, V1):
        for y in ELS[1:]:
            img, fc, fv = translation_symmetry(V, y)
            ok &= img is not None and fv == fc + 1
            n += 1
    check('D10(f) Lemma 43.1: every translation of AG(2, 7) is an unsigned symmetry of V0 and of V1 and fixes exactly '
          'one more vertex than coordinates', ok, f'{n} symmetries')


# ---------------------------------------------------------------- (g) experiments
_W = {}


def wmat(vals):
    key = tuple(int(x) % 7 for x in vals)
    if key not in _W:
        W = np.array(St.norm49_vectors(list(key)), dtype=np.int64).T
        good = W.shape == (len(key), len(key)) and np.array_equal(W.T @ W, 49 * np.eye(len(key), dtype=np.int64))
        _W[key] = W if good else None
    return _W[key]


def step(V, v):
    S = np.nonzero(v % 7)[0]
    W = wmat(v[S])
    if W is None:
        return None
    blk = W.T @ V[S]
    if np.any(blk % 7):
        return None
    V2 = V.copy()
    V2[S] = blk // 7
    return V2


def survey(V, iters, rng, p=3, wmax=10):
    """Lee-Brickell words of C_V-perp of weight <= wmax; their types; the valid steps and what they do"""
    t = hub(V)
    Kp = np.array(D.kernel7(V.T), dtype=np.int64) % 7
    words = DL.isd_short(Kp, wmax, iters, rng, p=p)
    stat = collections.Counter()
    for w in words:
        ty = DL.step_type(w)
        if ty is None:
            stat[('no type', int(np.count_nonzero(w)))] += 1
            continue
        V2 = step(V, w)
        if V2 is None:
            stat[(ty, 'not a step')] += 1
            continue
        assert is_simplex(V2)
        t2 = hub(V2)
        same = not np.any((np.abs(t2) % 5 != np.abs(t) % 5) & (np.abs(t2) % 5 != (-np.abs(t)) % 5))
        stat[(ty, 'step', 'row 0' if w[0] % 7 else 'not row 0', 'hub mod 10 kept' if same else 'hub mod 10 changed')] += 1
    return Kp.shape[0], len(words), stat


def walk(V, nsteps, rng, verbose=False):
    """reflection walk: at each simplex the quick moves (pair_moves); go to the one of least excess (sometimes one of
    the ten best).  Records excess, 7-rank, hub classes and whether row 0 changed."""
    rows = []
    h0, row0 = hub10(hub(V)), V[0].copy()
    for it in range(nsteps + 1):
        t = hub(V)
        R = D.pair_moves(V)
        rows.append((it, D.excess(V), D.rank7(V), hub10(t), len(R), bool(np.all(t % 2)), np.array_equal(V[0], row0),
                     all(int(t @ r) % 70 == 0 for r in R)))
        if verbose:
            print(f'{it:3d}  excess {rows[-1][1]:5d}  7-rank {rows[-1][2]:2d}  hub classes (n1, n3, n5) {rows[-1][3]}  '
                  f'quick moves {len(R):4d}  row 0 kept {rows[-1][6]}', flush=True)
        if it == nsteps or not R:
            break
        cand = sorted((D.excess(D.reflect(V, r)), rng.random(), i) for i, r in enumerate(R))
        k = 0 if rng.random() < 0.7 else int(rng.integers(0, min(10, len(cand))))
        V = D.reflect(V, R[cand[k][2]])
    return rows, h0


def part_g(V0, V1, rng, fast):
    dim0, nw0, st0 = survey(V0, 4 if fast else 10, rng)
    steps0 = {k: v for k, v in st0.items() if k[1] == 'step'}
    check('D10(g) control at V0: Lee-Brickell with p = 3 finds (2,2,2) and (4,6,0) steps (all keep row 0 and the hub '
          'mod 10)', any(k[0] == (2, 2, 2) for k in steps0) and any(k[0] == (4, 6, 0) for k in steps0) and
          all(k[2] == 'not row 0' and k[3] == 'hub mod 10 kept' for k in steps0),
          f'dim C_V-perp {dim0}, {nw0} words; ' + ', '.join(f'{k[0]}: {v}' for k, v in sorted(steps0.items())))
    dim1, nw1, st1 = survey(V1, 15 if fast else 60, rng)
    check('D10(g) at V1 the same finder sees words of C_V-perp of weight <= 10 but no 7-neighbour step',
          nw1 > 0 and not any(k[1] == 'step' for k in st1),
          f'dim C_V-perp {dim1}, {nw1} words: ' + ', '.join(f'{k}: {v}' for k, v in sorted(st1.items(), key=str)))
    rows, h0 = walk(V1, 6 if fast else 40, rng)
    check('D10(g) reflection walk from V1: t odd, every quick move has t.r in 70 Z, the hub classes and row 0 never '
          'change', all(r[5] and r[6] and r[7] and r[3] == h0 for r in rows),
          f'{len(rows) - 1} steps, excess {rows[0][1]} -> {min(r[1] for r in rows)}, 7-rank {rows[0][2]} -> '
          f'{rows[-1][2]} (range {min(r[2] for r in rows)}-{max(r[2] for r in rows)}), hub classes {h0}')


def main_checks(fast):
    t0 = time.time()
    rng = np.random.default_rng(1)
    print('D10: starts without a frozen row (DESCENT.md Part 9)')
    V0, V1 = part_a()
    part_b(V0, V1)
    part_c(rng, fast)
    part_d()
    part_e(rng)
    part_f(V0, V1)
    part_g(V0, V1, rng, fast)
    print(('ALL CHECKS PASS' if not D.FAILS else f'{len(D.FAILS)} CHECKS FAILED') + f'  ({time.time() - t0:.0f}s)')
    sys.exit(1 if D.FAILS else 0)


def main():
    if len(sys.argv) > 1 and sys.argv[1] == 'walk':
        rng = np.random.default_rng(int(sys.argv[2]))
        rows, h0 = walk(V1_start(), int(sys.argv[3]), rng, verbose=True)
        sys.exit(0 if all(r[5] and r[6] and r[7] and r[3] == h0 for r in rows) else 1)
    main_checks('--fast' in sys.argv)


if __name__ == '__main__':
    main()
