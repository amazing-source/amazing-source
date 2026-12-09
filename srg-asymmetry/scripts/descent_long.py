"""D7: walks of any length from the start (DESCENT.md Part 6).

(a) Lemma 24.1 and Corollary 24.2: every 7-neighbour step changes the 7-rank by exactly one, up when v is not in C_V
    and down when it is; the reverse step (along lambda) comes back; an up-step shrinks ker(V mod 7), a down-step
    enlarges it.
(b) Lemma 24.3: the code col(Qbar) is the space of F_7-valued functions of bidegree <= (3, 3) in z and conj(z); three
    concentric circles give a word of weight 25; four give a function of weight 17 that is not in the code (control).
    Information-set decoding finds no word lighter than 25 (heuristic; --full adds the exact check, see (b')).
(c) Lemma 25.1: every way to place the entries of a step of support <= 10 on points, two coordinates per point, with
    block sums zero, a circle pattern, or a line pattern next to x_0 (an exhaustive list).
(d) Theorem 25.3: random up-walks of every kind keep a home structure; (H) is checked exactly at every simplex, and
    the controls fail.
(e) Lemmas 26.1, 26.2 and Theorem 26.3: gamma_q = V0 (e_0 - e_{1+q} - e_{50+q}); random pair walks, up and down, keep
    e_0 and every home sum f_p as vectors of the ambient space, and (H).
(f) Proposition 24.4 and observed: at simplices of up-walks touching at most 35 coordinates, the complete list of
    down-steps; each lies in V ker(V0 mod 7), keeps (H) and walks back down to V0. Mixed walks with down-steps from
    short words of all of C_V and two-line moves found exhaustively keep (H) and the start below them (observed).

(b') --full: the exact minimum distance of col(Qbar) by a Brouwer-Zimmermann enumeration (descent_mindist.c, compiled
    with cc -O3; about 1 minute), with a control code where the enumeration must find a lighter word.

Usage: python3 -I descent_long.py          (about 5 minutes; writes nothing, prints the report)
       python3 -I descent_long.py --fast   (about 20 seconds: shorter walks, fewer samples)
       python3 -I descent_long.py --full   (adds (b'), about 1 minute more)
       python3 -I descent_long.py walk SEED NSTEPS   (one long mixed walk as in (f), a line per step; §27 uses
                                                      seeds 21-24 with 250 steps, about 5 minutes each)
"""
import itertools
import os
import subprocess
import sys
import tempfile
import time

import flint
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import descent_depth2 as M  # noqa: E402
import descent_hub as Hb  # noqa: E402
import descent_steps as St  # noqa: E402
from descent_calibration import check, info  # noqa: E402

INV = St.INV
ONE49 = np.ones(49, dtype=np.int64)


# ---------------------------------------------------------------- linear algebra mod 7
def rref_rows(A):
    F = flint.nmod_mat([[int(x) % 7 for x in row] for row in np.atleast_2d(A).tolist()], 7)
    R = F.rref()[0]
    R = np.array([[int(R[i, j]) for j in range(R.ncols())] for i in range(R.nrows())], dtype=np.int64)
    return R[np.any(R, axis=1)] if R.size else R


def colbasis(A):
    """rows spanning the column space of A (mod 7)"""
    return rref_rows(np.asarray(A).T)


def in_colspace(V, v):
    return M.rank7(np.column_stack([V, v])) == M.rank7(V)


def kernel_inside(Ka, Kb):
    """span(Ka columns) inside span(Kb columns)"""
    return M.rank7(np.hstack([Ka, Kb]).T) == M.rank7(Kb.T)


def words(B):
    """all projective words of the row space of B"""
    d = B.shape[0]
    out = []
    for lead in range(d):
        rest = d - lead - 1
        n = 7 ** rest
        Cf = np.zeros((n, d), dtype=np.int64)
        Cf[:, lead] = 1
        idx = np.arange(n)
        for j in range(rest):
            Cf[:, lead + 1 + j] = (idx // 7 ** j) % 7
        out.append((Cf @ B) % 7)
    return np.concatenate(out) if out else np.zeros((0, B.shape[1]), dtype=np.int64)


def isd_short(G, wmax, iters, rng, p=3):
    """Lee-Brickell search for words of weight <= wmax in the row space of G (finds words; proves nothing)"""
    n = G.shape[1]
    found = {}
    for _ in range(iters):
        perm = rng.permutation(n)
        R = rref_rows(G[:, perm])[:, np.argsort(perm)]
        kk = R.shape[0]
        for t in range(1, p + 1):
            cs = np.array([(1,) + c for c in itertools.product(range(1, 7), repeat=t - 1)], dtype=np.int64)
            for rows in itertools.combinations(range(kk), t):
                Wd = (cs @ R[list(rows)]) % 7
                wt = np.count_nonzero(Wd, axis=1)
                for wv in Wd[wt <= wmax]:
                    nz = int(np.nonzero(wv)[0][0])
                    found[tuple(((wv * int(INV[wv[nz]])) % 7).tolist())] = True
    return [np.array(w, dtype=np.int64) for w in found]


# ---------------------------------------------------------------- home structures
def start_homes():
    h = np.array([-1] + [i - 1 for i in range(1, 50)] + [i - 50 for i in range(50, 99)], dtype=np.int64)
    return h, np.ones(99, dtype=np.int64)


def home_matrix(h, eps):
    S = np.zeros((49, 99), dtype=np.int64)
    for i in range(1, 99):
        S[h[i], i] = eps[i]
    return S


def check_H(V, h, eps, H, h0):
    """(H): every x in L_V/7 has Qbar sigma_h(x) = 3 x_0 1 (in the syndrome form of D4(d): H Qbar-rows and h0 = H s1
    with Qbar s1 = 1), and every point is the home of exactly two coordinates"""
    N = M.nullspace7(V.T)
    Sh = home_matrix(h, eps) % 7
    ok = not np.any(((H @ (Sh @ N % 7)) - 3 * np.outer(h0, N[0])) % 7)
    two = all(np.sum(h[1:] == p) == 2 for p in range(49))
    return ok and two


def coords_at(h):
    at = {p: [] for p in range(49)}
    for i in range(1, 99):
        at[int(h[i])].append(i)
    return at


def table_homes(v, h, eps):
    """Lemma 25.2: the homes of the new rows of the step along v, from the rows of Yh - lambda u^T; None if the table
    does not have that shape"""
    S = [i for i in range(99) if v[i] % 7]
    vS = np.array([int(v[i]) for i in S], dtype=np.int64)
    W = M.table_W(vS)
    if W.shape != (len(S), len(S)) or not np.array_equal(W.T @ W, 49 * np.eye(len(S), dtype=np.int64)):
        return None
    inv0 = int(INV[vS[0] % 7])
    lam = np.array([M.sym(W[0, k] * inv0) for k in range(len(S))], dtype=np.int64)
    Y = (W - np.outer(vS, lam)) // 7
    homes = sorted({int(h[i]) for i in S})
    Yh = np.zeros((len(S), len(homes)), dtype=np.int64)
    for a, i in enumerate(S):
        Yh[:, homes.index(int(h[i]))] += eps[i] * Y[a, :]
    Yh %= 7
    lam7 = lam % 7
    u = np.array([max(range(7), key=lambda t: int(np.sum((Yh[:, c] - lam7 * t) % 7 == 0)))
                  for c in range(len(homes))], dtype=np.int64)
    E = (Yh - np.outer(lam7, u)) % 7
    newh, neweps = {}, {}
    for k in range(len(S)):
        nz = np.nonzero(E[k])[0]
        if len(nz) != 1 or int(E[k, nz[0]]) not in (1, 6):
            return None
        newh[S[k]] = homes[nz[0]]
        neweps[S[k]] = 1 if int(E[k, nz[0]]) == 1 else -1
    return newh, neweps


def apply_step(V, v, h, eps, V0):
    """the step along F_7 v with the homes carried along.  The shape of Lemma 25.2 needs the right representative of
    the line F_7 v (mu = 1 for circle steps), so the six scalings are tried.  Returns (V', h', eps') or None"""
    for c in range(1, 7):
        vc = np.array([M.sym(c * int(a)) for a in v], dtype=np.int64)
        res = table_homes(vc, h, eps)
        if res is None:
            continue
        V1 = St.step(V, vc)
        if V1 is None or not Hb.is_simplex(V1) or not np.array_equal(V1[0], V0[0]):
            return None
        h1, e1 = h.copy(), eps.copy()
        for i, p in res[0].items():
            h1[i] = p
            e1[i] = res[1][i]
        return V1, h1, e1
    return None


def step_type(vals):
    vals = [int(x) % 7 for x in vals if int(x) % 7]
    if not vals or len(vals) > 14:
        return None
    return St.TYPE_OF.get(St.pattern(vals))


# ---------------------------------------------------------------- random steps in home terms
ALLC = None


def all_circle_words(H):
    global ALLC
    if ALLC is None:
        ALLC = [(pts, M.circle_word(H, pts)) for (c, r, pts) in M.all_circles()]
    return ALLC


def candidate(h, eps, rng, H, kinds, touched=()):
    """a random vector of one of the given kinds, in home terms; with probability 0.6 it meets the points already
    touched by the walk (so that steps interact)"""
    at = coords_at(h)
    kind = kinds[rng.integers(len(kinds))]
    v = np.zeros(99, dtype=np.int64)
    near = len(touched) > 0 and rng.random() < 0.6
    if kind in ('p222', 'p460', 'r620', 'r1400'):
        m, d = {'p222': (3, [1, 2, 3]), 'p460': (5, [1, 1, 2, 2, 2]), 'r620': (4, [1, 1, 1, 2]),
                'r1400': (7, [1] * 7)}[kind]
        if near:
            pool = sorted(touched)
            k = min(len(pool), int(rng.integers(1, m + 1)))
            first = [int(x) for x in rng.choice(pool, k, replace=False)]
            D = first + [int(x) for x in rng.permutation(49) if x not in first][:m - k]
        else:
            D = rng.choice(49, m, replace=False)
        d = rng.permutation(d) * rng.choice([1, -1], m)
        for p, t in zip(D, d):
            c1, c2 = at[int(p)]
            v[c1], v[c2] = eps[c1] * t, -eps[c2] * t
    elif kind == 'circ':
        cs = all_circle_words(H)
        if near:
            cs = [c for c in cs if len(set(c[0]) & set(touched)) >= 2] or cs
        pts, sg = cs[rng.integers(len(cs))]
        split = set(rng.choice(8, 2, replace=False).tolist())
        for j, (p, s) in enumerate(zip(pts, sg)):
            c1, c2 = at[p]
            if j in split:
                v[c1], v[c2] = eps[c1] * 4 * s, eps[c2] * 4 * s
            else:
                c = (c1, c2)[rng.integers(2)]
                v[c] = eps[c] * s
    elif kind == 'line2':
        E = Hb.ELS
        p, d1, d2 = E[rng.integers(49)], Hb.DIRS[rng.integers(8)], Hb.DIRS[rng.integers(8)]
        if d1 == d2:
            l1, l2, c = Hb.line(p, d1), Hb.line(E[rng.integers(49)], d1), -1
            if set(l1) & set(l2):
                return v, kind
        else:
            l1, l2, c = Hb.line(p, d1), Hb.line(p, d2), -Hb.chi(d1) * Hb.chi(d2)
        v = two_line_vector(l1, l2, c, at, eps, rng)
    return v, kind


def two_line_vector(l1, l2, c, at, eps, rng):
    """the (14, 0, 0) vector with block sums 1_l1 + c 1_l2 in home terms, random choices"""
    v = np.zeros(99, dtype=np.int64)
    sig = {}
    for y in l1:
        sig[y] = sig.get(y, 0) + 1
    for y in l2:
        sig[y] = sig.get(y, 0) + c
    for y, s in sig.items():
        c1, c2 = at[Hb.IDX[y]]
        if s == 0:
            t = int(rng.choice([1, -1]))
            v[c1], v[c2] = eps[c1] * t, -eps[c2] * t
        elif abs(s) == 2:
            v[c1], v[c2] = eps[c1] * (s // 2), eps[c2] * (s // 2)
        else:
            cc = (c1, c2)[rng.integers(2)]
            v[cc] = eps[cc] * s
    return v


LINES = None


def two_line_members(V, h, eps, rng):
    """for a random pair of lines (meeting, or parallel), every two-line vector in home terms that lies in L_V/7:
    all choices of coordinates (and signs where the block sum is 0) are tested at once"""
    global LINES
    if LINES is None:
        LINES = {}
        for p in Hb.ELS:
            for d in Hb.DIRS:
                LINES[tuple(sorted(Hb.line(p, d)))] = d
        LINES = list(LINES.items())
    at = coords_at(h)
    (a, da), (b, db) = [LINES[i] for i in rng.choice(len(LINES), 2, replace=False)]
    if da == db:
        if set(a) & set(b):
            return []
        c = -1
    else:
        c = -Hb.chi(da) * Hb.chi(db)
    sig = {}
    for y in a:
        sig[y] = sig.get(y, 0) + 1
    for y in b:
        sig[y] = sig.get(y, 0) + c
    base = np.zeros(99, dtype=np.int64)
    alt0, alt1 = [], []
    for y, s in sig.items():
        c1, c2 = at[Hb.IDX[y]]
        u1, u2 = np.zeros(99, dtype=np.int64), np.zeros(99, dtype=np.int64)
        if abs(s) == 2:
            base[c1], base[c2] = eps[c1] * (s // 2), eps[c2] * (s // 2)
            continue
        if s == 0:
            u1[c1], u1[c2] = eps[c1], -eps[c2]
            u2 = -u1
        else:
            u1[c1], u2[c2] = eps[c1] * s, eps[c2] * s
        alt0.append(u1)
        alt1.append(u2)
    n = len(alt0)
    bits = (np.arange(2 ** n)[:, None] >> np.arange(n)[None, :]) & 1
    X = base[None, :] + bits @ np.stack(alt1) + (1 - bits) @ np.stack(alt0)
    return list(X[~np.any((X @ V) % 7, axis=1)])


def random_up_step(V, h, eps, rng, H, V0, kinds, tries=20000, touched=(), must=True):
    for _ in range(tries):
        v, kind = candidate(h, eps, rng, H, kinds, touched)
        if not np.any(v % 7) or np.any(V.T @ v % 7) or in_colspace(V, v):
            continue
        res = apply_step(V, v, h, eps, V0)
        if res is not None:
            return res + (v, kind)
    if must:
        raise RuntimeError(f'no up-step found in {tries} tries ({kinds})')
    return None


def touched_points(h, v):
    return {int(h[i]) for i in range(1, 99) if v[i] % 7}


def setup_all():
    C, V0, Qm, H, h0 = M.setup()
    Qz = np.array(Qm, dtype=np.int64)
    Qz = np.where(Qz == 6, -1, Qz)
    return C, V0, Qz, H, h0


def reverse_vector(v):
    S = [i for i in range(99) if v[i] % 7]
    W = M.table_W(np.array([int(v[i]) for i in S], dtype=np.int64))
    inv0 = int(INV[int(v[S[0]]) % 7])
    lam = np.zeros(99, dtype=np.int64)
    for k, i in enumerate(S):
        lam[i] = M.sym(W[0, k] * inv0)
    return lam


def down_words(V, U):
    """the step-shaped words of C_V supported on U (a complete list when |U| <= 35, Proposition 24.4)"""
    Uc = [i for i in range(99) if i not in set(U)]
    K = M.nullspace7(V[Uc])
    B = rref_rows(((V[U] @ K) % 7).T)
    out = []
    if B.shape[0] == 0:
        return out, 0
    assert B.shape[0] <= 9, 'too many words to list'
    for x in words(B):
        if np.count_nonzero(x) <= 14 and step_type(x) is not None:
            vv = np.zeros(99, dtype=np.int64)
            vv[U] = [M.sym(a) for a in x]
            out.append(vv)
    return out, B.shape[0]


# ---------------------------------------------------------------- (a) up and down
def part_a(V0, H, h0, rng, fast):
    print('D7(a). Lemma 24.1 and Corollary 24.2: every step changes the 7-rank by exactly one')
    t0 = time.time()
    kinds = ['p222', 'p460', 'r620', 'circ', 'r1400', 'line2']
    walks, length = (3, 4) if fast else (8, 5)
    n_up = n_down = bad = back = nest_up = nest_down = 0
    for _ in range(walks):
        V, (h, eps), U, T = V0.copy(), start_homes(), set(), set()
        for _ in range(length):
            V1, h1, e1, v, kind = random_up_step(V, h, eps, rng, H, V0, kinds, touched=T)
            n_up += 1
            bad += (M.rank7(V1) != M.rank7(V) + 1)
            nest_up += kernel_inside(M.nullspace7(V1), M.nullspace7(V))
            lam = reverse_vector(v)
            Vb = St.step(V1, lam)
            back += ((not np.any(V1.T @ lam % 7)) and in_colspace(V1, lam) and Vb is not None
                     and St.signed_perm_equal(Vb, V))
            V, h, eps = V1, h1, e1
            U |= {i for i in range(99) if v[i] % 7}
            T |= touched_points(h, v)
            if len(U) <= 35:
                dws, _ = down_words(V, sorted(U))
                for w in dws:
                    V2 = St.step(V, w)
                    if V2 is None or not Hb.is_simplex(V2):
                        continue
                    n_down += 1
                    bad += (M.rank7(V2) != M.rank7(V) - 1)
                    nest_down += kernel_inside(M.nullspace7(V), M.nullspace7(V2))
    check('D7(a) up-steps (v not in C_V) raise the 7-rank by one, down-steps (v in C_V) lower it by one',
          bad == 0 and n_up > 0 and n_down > 0, f'{n_up} up-steps, {n_down} down-steps, {bad} exceptions')
    check('D7(a) the reverse vector lambda of an up-step lies in C_V\', and the step along it returns to V',
          back == n_up, f'{back} of {n_up}')
    check('D7(a) an up-step shrinks ker(V mod 7), a down-step enlarges it (Corollary 24.2)',
          nest_up == n_up and nest_down == n_down, f'({time.time() - t0:.0f}s)')


# ---------------------------------------------------------------- (b) the block code
F49 = [(a, b) for a in range(7) for b in range(7)]          # a + b i, i^2 = -1; index 7a + b as in descent_hub


def fmul(x, y):
    return ((x[0] * y[0] - x[1] * y[1]) % 7, (x[0] * y[1] + x[1] * y[0]) % 7)


def fpow(x, e):
    r = (1, 0)
    for _ in range(e):
        r = fmul(r, x)
    return r


def bidegree_space(dmax):
    """F_7-valued functions z -> sum c_ab z^a conj(z)^b (a, b <= dmax, c_ba = conj(c_ab)), as rows of length 49"""
    rows = []
    for a in range(dmax + 1):
        for b in range(a, dmax + 1):
            vals = [fmul(fpow(z, a), fpow(fpow(z, 7), b)) for z in F49]       # z^a zbar^b in F_49
            if a == b:
                rows.append([x[0] for x in vals])                              # N(z)^a lies in F_7
            else:
                # z^a zbar^b + conj = 2 Re, and i (z^a zbar^b - conj) = -2 Im: F_7-valued
                rows.append([(2 * x[0]) % 7 for x in vals])
                rows.append([(-2 * x[1]) % 7 for x in vals])
    return np.array(rows, dtype=np.int64)


def part_b(Qz, rng, fast):
    print('D7(b). Lemma 24.3: the block code col(Qbar) has minimum weight 25')
    t0 = time.time()
    assert [Hb.IDX[z] for z in F49] == list(range(49))
    Qb = Qz % 7
    B3 = bidegree_space(3)
    rkQ, rkB = M.rank7(Qb), M.rank7(B3)
    check('D7(b) col(Qbar) = the F_7-valued functions of bidegree <= (3, 3) in z, conj(z): both have dimension 16 '
          'and every column of Qbar is one of them', rkQ == 16 and rkB == 16 and M.rank7(np.vstack([B3, Qb])) == 16)
    norm = np.array([(z[0] * z[0] + z[1] * z[1]) % 7 for z in F49], dtype=np.int64)

    def circles(rs):
        f = np.ones(49, dtype=np.int64)
        for r in rs:
            f = f * (norm - r) % 7
        return f
    f3, f4 = circles([1, 2, 3]), circles([1, 2, 3, 4])
    check('D7(b) three concentric circles N(z) = 1, 2, 3: a word of col(Qbar) of weight 25',
          np.count_nonzero(f3) == 25 and M.rank7(np.vstack([Qb, f3])) == 16)
    check('D7(b) control: four concentric circles give weight 17, and that function is not in col(Qbar) '
          '(bidegree (4, 4))', np.count_nonzero(f4) == 17 and M.rank7(np.vstack([Qb, f4])) == 17)
    G = colbasis(Qb)
    found = isd_short(G, 25, 6 if fast else 25, rng, p=3)
    wts = sorted(int(np.count_nonzero(w)) for w in found)
    check('D7(b) information-set decoding finds words of weight 25 and none lighter (heuristic)',
          len(wts) > 0 and wts[0] == 25, f'{len(wts)} projective words of weight <= 25 found ({time.time() - t0:.0f}s)')
    return G


def part_b_full(G):
    print("D7(b'). Lemma 24.3, exact: the minimum distance of col(Qbar) by a Brouwer-Zimmermann enumeration")
    src = os.path.join(HERE, 'descent_mindist.c')
    with tempfile.TemporaryDirectory() as tmp:
        exe = os.path.join(tmp, 'mindist')
        subprocess.run(['cc', '-O3', '-march=native', '-o', exe, src], check=True)

        def run(Gm, target):
            data = f'{Gm.shape[0]} {Gm.shape[1]} {target}\n' + '\n'.join(' '.join(map(str, r)) for r in Gm.tolist())
            out = subprocess.run([exe], input=data, capture_output=True, text=True, check=True).stdout
            return out
        t0 = time.time()
        out = run(G, 0)
        info('mindist: ' + out.strip().splitlines()[-1])
        res = dict(kv.split('=') for kv in out.strip().splitlines()[-1].split())
        check('D7(b\') no nonzero word of weight <= 24 (every message of weight <= 7 on each of three disjoint '
              'information sets, and <= 8 on one of them, enumerated); a word of weight 25 is found',
              res.get('lower') == '25' and res.get('found') == '25', f'({time.time() - t0:.0f}s)')
        # control: append the four-circle function of weight 17; the enumeration must find it (or lighter)
        norm = np.array([(z[0] * z[0] + z[1] * z[1]) % 7 for z in F49], dtype=np.int64)
        f4 = np.ones(49, dtype=np.int64)
        for r in (1, 2, 3, 4):
            f4 = f4 * (norm - r) % 7
        G2 = rref_rows(np.vstack([G, f4]))
        out2 = run(G2, 17)
        res2 = dict(kv.split('=') for kv in out2.strip().splitlines()[-1].split())
        check('D7(b\') control: with the four-circle function added (dimension 17), the same enumeration finds a word '
              'of weight <= 17', int(res2.get('found', 99)) <= 17 and G2.shape[0] == 17, out2.strip().splitlines()[-1])


# ---------------------------------------------------------------- (c) the placements
def part_c():
    print('D7(c). Lemma 25.1: placements of the entries of a short step on points')
    NZ = range(1, 7)
    found = {}

    def tp(vals):
        return St.TYPE_OF.get(St.pattern(vals))
    for j in range(1, 6):                                   # block sums zero: pairs (a, -a)
        for avals in itertools.combinations_with_replacement(NZ, j):
            t = tp([x for a in avals for x in (a, (-a) % 7)])
            if t:
                found[t] = found.get(t, 0) + 1
    circ = {}
    for npair in range(3):                                  # 8 sums +-1: singles, split points, a zero point
        for zp in range(2):
            ns = 8 - npair
            if ns + 2 * npair + 2 * zp > 10:
                continue
            prs = [(a, (s - a) % 7) for s in (1, 6) for a in NZ if (s - a) % 7]
            for sing in itertools.combinations_with_replacement((1, 6), ns):
                for pp in itertools.combinations_with_replacement(prs, npair):
                    for zz in itertools.combinations_with_replacement(NZ, zp):
                        vals = list(sing) + [x for pr in pp for x in pr] + [x for a in zz for x in (a, (-a) % 7)]
                        t = tp(vals)
                        if t:
                            key = (npair, zp, t, tuple(sorted({tuple(sorted(pr)) for pr in pp})))
                            circ[key] = circ.get(key, 0) + 1
    line = 0
    for npair in range(3):                                  # x_0 = +-2 and 7 sums 1 (singles allowed +-1: a superset)
        for zp in range(2):
            ns = 7 - npair
            if 1 + ns + 2 * npair + 2 * zp > 10:
                continue
            prs = [(a, (1 - a) % 7) for a in NZ if (1 - a) % 7]
            for sing in itertools.combinations_with_replacement((1, 6), ns):
                for pp in itertools.combinations_with_replacement(prs, npair):
                    for zz in itertools.combinations_with_replacement(NZ, zp):
                        for x0 in (2, 5):
                            vals = [x0] + list(sing) + [x for pr in pp for x in pr] + \
                                [x for a in zz for x in (a, (-a) % 7)]
                            line += tp(vals) is not None
    check('D7(c) block sums zero: only the types (2, 2, 2), (4, 6, 0) and the reflection (6, 2, 0)',
          sorted(found) == [(2, 2, 2), (4, 6, 0), (6, 2, 0)], str(sorted(found)))
    shapes = sorted({k[:3] for k in circ})
    pairs = sorted({pr for k in circ for pr in k[3]})
    check('D7(c) a circle pattern: only type (4, 6, 0), with two split points carrying (4, 4) or (3, 3) and no other '
          'entries', shapes == [(2, 0, (4, 6, 0))] and pairs == [(3, 3), (4, 4)], f'{shapes}, split pairs {pairs}')
    check('D7(c) a line pattern next to x_0 = +-2 mu: no step type at all (the class count)', line == 0)
    # control: the same line patterns without x_0 (so with room for one more entry) do contain step types
    ctl = 0
    for npair in range(3):
        for zp in range(2):
            ns = 7 - npair
            if ns + 2 * npair + 2 * zp > 10:
                continue
            prs = [(a, (1 - a) % 7) for a in NZ if (1 - a) % 7]
            for sing in itertools.combinations_with_replacement((1, 6), ns):
                for pp in itertools.combinations_with_replacement(prs, npair):
                    for zz in itertools.combinations_with_replacement(NZ, zp):
                        vals = list(sing) + [x for pr in pp for x in pr] + [x for a in zz for x in (a, (-a) % 7)]
                        ctl += tp(vals) is not None
    check('D7(c) control: the same line patterns without x_0 do contain step types (e.g. (6, 0, 4))', ctl > 0,
          f'{ctl} patterns')


# ---------------------------------------------------------------- (d) up-walks
def part_d(V0, H, h0, rng, fast):
    print('D7(d). Theorem 25.3: up-walks keep a home structure')
    t0 = time.time()
    kinds = ['p222', 'p460', 'r620', 'r1400', 'circ', 'circ', 'line2']
    walks, length = (3, 10) if fast else (8, 20)
    steps = okH = 0
    seen = {}
    ranks = []
    ctrl_circle = ctrl_pair = n_circle = n_pair = 0
    for _ in range(walks):
        V, (h, eps), T = V0.copy(), start_homes(), set()
        for _ in range(length):
            res = random_up_step(V, h, eps, rng, H, V0, kinds, tries=40000, touched=T, must=False)
            if res is None:
                break
            V1, h1, e1, v, kind = res
            T |= touched_points(h, v) | touched_points(h1, v)
            steps += 1
            seen[kind] = seen.get(kind, 0) + 1
            okH += check_H(V1, h1, e1, H, h0)
            if kind == 'circ' and n_circle < 8:                 # control: the old homes fail after a circle step
                n_circle += 1
                ctrl_circle += not check_H(V1, h, eps, H, h0)
            if kind in ('p222', 'p460') and n_pair < 8:          # control: swap the homes of two new rows
                S = [i for i in range(99) if v[i] % 7]
                a = S[0]
                b = next(i for i in S if h1[i] != h1[a])
                hs = h1.copy()
                hs[a], hs[b] = h1[b], h1[a]
                n_pair += 1
                ctrl_pair += not check_H(V1, hs, e1, H, h0)
            V, h, eps = V1, h1, e1
        ranks.append(M.rank7(V))
    check('D7(d) every simplex of every up-walk satisfies (H) with the homes carried along (exact)',
          okH == steps and steps > 0, f'{steps} steps {dict(sorted(seen.items()))}, final 7-ranks {ranks}')
    check('D7(d) control: after a circle step the old homes fail (H)', ctrl_circle == n_circle and n_circle > 0,
          f'{ctrl_circle} of {n_circle}')
    check('D7(d) control: after a pair step, swapping the homes of two new rows fails (H)',
          ctrl_pair == n_pair and n_pair > 0, f'{ctrl_pair} of {n_pair} ({time.time() - t0:.0f}s)')


# ---------------------------------------------------------------- (e) gamma_q and pair walks
def in_lattice(V0, G):
    """columns of G in V0 Z^99, exactly"""
    X = V0.T @ G
    if np.any(X % 49):
        return False
    Y = X // 49
    s = Y.sum(axis=0)
    if np.any(s % 100):
        return False
    n = Y - np.outer(np.ones(99, dtype=np.int64), s // 100)
    return np.array_equal(V0 @ n, G)


def home_sums(V0, V, h, eps):
    """49 x (the frame of V in the coordinates of V0's frame): F49 = V0 V^T - t0 tV^T; returns F49 S_h^T and F49"""
    t0v = V0 @ np.ones(99, dtype=np.int64) // 10
    tv = V @ np.ones(99, dtype=np.int64) // 10
    F49 = V0 @ V.T - np.outer(t0v, tv)
    return F49 @ home_matrix(h, eps).T, F49


def part_e(V0, Qz, H, h0, rng, fast):
    print('D7(e). Lemmas 26.1, 26.2 and Theorem 26.3: gamma_q and pair walks')
    t0 = time.time()
    h, eps = start_homes()
    S = home_matrix(h, eps)
    e0 = np.eye(99, dtype=np.int64)[0]
    G = (Qz @ S).T - 10 * np.outer(e0, ONE49)                    # column q = gamma_q
    N = np.zeros((99, 49), dtype=np.int64)
    for q in range(49):
        N[0, q], N[1 + q, q], N[50 + q, q] = 1, -1, -1
    check('D7(e) Q = Q^T, Q^2 = 49 I - J (the Paley conference matrix)',
          np.array_equal(Qz, Qz.T) and np.array_equal(Qz @ Qz, 49 * np.eye(49, dtype=np.int64) - 1))
    check('D7(e) gamma_q = sum_p chi(q - p) f_p - 10 e_0 equals V0 (e_0 - e_{1+q} - e_{50+q}), so lies in Lambda',
          np.array_equal(V0 @ N, G) and in_lattice(V0, G))
    check('D7(e) the Gram matrix of the gamma_q is 98(I + J)', np.array_equal(G.T @ G, 98 * (np.eye(49, dtype=np.int64) + 1)))
    G3 = G + 7 * np.outer(e0, ONE49)
    check('D7(e) control: g_q = gamma_q + 7 e_0 (norm 105) is not in Lambda; mod 7 it lies in C_V0 (this is (H))',
          not any(in_lattice(V0, G3[:, q:q + 1]) for q in range(49)) and M.rank7(np.hstack([V0, G3])) == M.rank7(V0))
    kinds = ['p222', 'p460', 'r620', 'r1400']
    walks, length = (3, 12) if fast else (6, 25)
    f0 = 49 * S.T

    def pair_down(V, h, eps, cands):
        """the first word in cands that is a pair step in home terms and goes down"""
        cands = [w for w in cands if step_type(w) is not None and not np.any(home_matrix(h, eps) @ w)]
        rng.shuffle(cands)
        for w in cands:
            res = apply_step(V, w, h, eps, V0)
            if res is not None and M.rank7(res[0]) == M.rank7(V) - 1:
                return res
        return None

    n_up = n_down = n_isd = okf = okH = stuck = 0
    for _ in range(walks):
        V, (h, eps), U, T = V0.copy(), start_homes(), set(), set()
        for _ in range(length):
            res = None
            if len(U) and len(U) <= 35 and rng.random() < 0.45:
                res = pair_down(V, h, eps, down_words(V, sorted(U))[0])     # the complete list (Proposition 24.4)
                n_down += res is not None
            if res is None:
                up = random_up_step(V, h, eps, rng, H, V0, kinds, touched=T, must=False)
                if up is not None:
                    res = up[:3]
                    U |= {i for i in range(99) if up[3][i] % 7}
                    T |= touched_points(up[1], up[3])
                    n_up += 1
            if res is None:                     # no pair up-step found: short words of all of C_V (a search)
                res = pair_down(V, h, eps, [np.array([M.sym(a) for a in w], dtype=np.int64)
                                            for w in isd_short(colbasis(V % 7), 14, 4, rng, p=2)])
                n_down += res is not None
                n_isd += res is not None
            if res is None:
                stuck += 1
                break
            V, h, eps = res
            fs, F49 = home_sums(V0, V, h, eps)
            okf += np.array_equal(fs, f0) and np.array_equal(F49 @ e0, 49 * e0)
            okH += check_H(V, h, eps, H, h0)
    tot = n_up + n_down
    check('D7(e) along pair walks e_0 and every home sum f_p stay the same vectors of the ambient space',
          okf == tot and n_down > 0, f'{n_up} up-steps, {n_down} down-steps ({n_isd} found by the search on all of '
          f'C_V); {stuck} of {walks} walks ended early, with no pair step found')
    check('D7(e) and (H) holds at every simplex', okH == tot)
    moved, stay = [], []
    for kind in ('circ', 'line2'):
        for _ in range(3):
            res = random_up_step(V0.copy(), *start_homes(), rng, H, V0, [kind])
            fs, _ = home_sums(V0, res[0], res[1], res[2])
            moved.append(not np.array_equal(fs, f0))
            X = fs @ Qz.T                                           # 49 (the new gamma_q + 10 e_0), in V0's frame
            stay.append(sum(not np.any(X[:, q] % 49) and in_lattice(V0, X[:, q:q + 1] // 49 - 10 * e0[:, None])
                            for q in range(49)))
    check('D7(e) control: after one circle step or one two-line move the home sums are not the old ones, and some '
          'gamma_q leave Lambda (they stay in Lambda + 7L, which is (H))', all(moved) and max(stay) < 49,
          f'gamma_q still in Lambda: {stay[:3]} after circle steps, {stay[3:]} after two-line moves '
          f'({time.time() - t0:.0f}s)')


# ---------------------------------------------------------------- (f) down-steps and mixed walks
def descend(V, h, eps, U, H, h0, V0, rng, budget=40):
    allH = True
    while M.rank7(V) > 16 and budget > 0:
        budget -= 1
        dws, _ = down_words(V, U)
        rng.shuffle(dws)
        for w in dws:
            res = apply_step(V, w, h, eps, V0)
            if res is not None and M.rank7(res[0]) == M.rank7(V) - 1:
                V, h, eps = res
                allH &= check_H(V, h, eps, H, h0)
                break
        else:
            return False, allH
    return (St.signed_perm_equal(V, V0) if M.rank7(V) == 16 else False), allH


def part_f(V0, Qz, H, h0, rng, fast):
    print('D7(f). Proposition 24.4 and observed: down-steps and mixed walks')
    t0 = time.time()
    K0 = M.nullspace7(V0)
    kinds = ['p222', 'p460', 'r620', 'r1400', 'circ', 'circ', 'line2']
    walks, length = (4, 4) if fast else (12, 6)
    n_dw = inB = keepH = back = backH = nsimp = xb = 0
    for _ in range(walks):
        V, (h, eps), U, T = V0.copy(), start_homes(), set(), set()
        for _ in range(length):
            V, h, eps, v, kind = random_up_step(V, h, eps, rng, H, V0, kinds, touched=T)
            U |= {i for i in range(99) if v[i] % 7}
            T |= touched_points(h, v)
            if len(U) > 35:
                break
            nsimp += 1
            Bm = colbasis((V @ K0) % 7)
            dws, dimX = down_words(V, sorted(U))
            xb += dimX == Bm.shape[0] == M.rank7(V) - 16 and M.rank7(np.vstack([Bm, rref_rows(
                np.array([w % 7 for w in dws]))])) == Bm.shape[0] if dws else dimX == Bm.shape[0] == M.rank7(V) - 16
            for w in dws:
                res = apply_step(V, w, h, eps, V0)
                if res is None or M.rank7(res[0]) != M.rank7(V) - 1:
                    continue
                n_dw += 1
                inB += M.rank7(np.vstack([Bm, w % 7])) == Bm.shape[0]
                keepH += check_H(*res, H, h0)
                ok, allH = descend(*res, sorted(U), H, h0, V0, rng)
                back += ok
                backH += allH
    check('D7(f) at simplices of up-walks touching <= 35 coordinates, the words of C_V on U are exactly B = '
          'V ker(V0 mod 7), of dimension (7-rank - 16); every down-step (complete list) lies in B, keeps (H), and '
          'walks back down to V0 itself through simplices with (H)',
          n_dw > 0 and inB == n_dw == keepH == back == backH and xb == nsimp,
          f'{nsimp} simplices, {n_dw} down-steps: in B {inB}, (H) {keepH}, back to V0 {back} ({time.time() - t0:.0f}s)')
    t1 = time.time()
    st = mixed_walk(V0, Qz, H, h0, rng, 40 if fast else 150)
    tot = st['up'] + st['down']
    check('D7(f) a mixed walk (two-line moves found exhaustively, down-steps from short words of all of C_V): (H) '
          'and ker(V mod 7) inside ker(V0 mod 7) at every simplex (observed)',
          st['H'] == tot == st['below'] and st['down'] > 0 and st['line2'] > 0,
          f"{st['up']} up ({st['line2']} two-line), {st['down']} down ({st['down-line2']} two-line), "
          f"{st['uncovered']} down-steps not covered by the theorems ({time.time() - t1:.0f}s)")


def isd_down(V, h, eps, rng, V0, iters):
    """a down-step from the short words of all of C_V that ISD finds (a search): (V', h', eps', w), or None"""
    rank = M.rank7(V)
    cands = [w for w in isd_short(colbasis(V % 7), 14, iters, rng, p=2) if step_type(w) is not None]
    rng.shuffle(cands)
    for w in cands:
        w = np.array([M.sym(a) for a in w], dtype=np.int64)
        res = apply_step(V, w, h, eps, V0)
        if res is not None and M.rank7(res[0]) == rank - 1:
            return res + (w,)
    return None


def gammas_in_lattice(V0, Qz, V, h, eps):
    """how many of the 49 vectors gamma_q = sum_p chi(q - p) f_p - 10 e_0 (homes of V) lie in Lambda"""
    fs, _ = home_sums(V0, V, h, eps)
    X = fs @ Qz.T
    e0 = np.eye(99, dtype=np.int64)[:, :1]
    return sum(not np.any(X[:, q] % 49) and in_lattice(V0, X[:, q:q + 1] // 49 - 10 * e0) for q in range(49))


def mixed_walk(V0, Qz, H, h0, rng, nsteps, log=False):
    """a walk of up- and down-steps from V0: down-steps from short words of all of C_V (forced at 7-rank >= 28),
    two-line moves found exhaustively (up or down), and random up-steps of the other kinds; (H) with the carried
    homes and ker(V mod 7) inside ker(V0 mod 7) are checked at every simplex.  A down-step is 'covered' by
    Theorem 26.3's mechanism when it is a pair step in home terms taken where all 49 gamma_q lie in Lambda; the
    others are what Conjecture 27.1 is about"""
    K0 = M.nullspace7(V0)
    st = {'up': 0, 'line2': 0, 'down': 0, 'down-line2': 0, 'H': 0, 'below': 0, 'stuck': 0, 'uncovered': 0,
          'uncovered H': 0}
    V, (h, eps), T = V0.copy(), start_homes(), set()
    t1 = time.time()
    while st['up'] + st['down'] < nsteps:
        rank = M.rank7(V)
        res, kind, x = None, None, None
        if rank > 18 and (rank >= 28 or rng.random() < 0.4):
            r4 = isd_down(V, h, eps, rng, V0, 4)
            if r4 is not None:
                res, x, kind = r4[:3], r4[3], 'down'
        if res is None and rng.random() < 0.5:
            for _ in range(40):
                for y in two_line_members(V, h, eps, rng):
                    res = apply_step(V, y, h, eps, V0)
                    if res is not None:
                        kind, x = ('line2' if M.rank7(res[0]) == rank + 1 else 'down-line2'), y
                        T |= touched_points(res[1], y)
                        break
                if res is not None:
                    break
        if res is None:
            up = random_up_step(V, h, eps, rng, H, V0, ['p222', 'p460', 'circ', 'r620'], tries=40000, touched=T,
                                must=False)
            if up is not None:
                res, kind, x = up[:3], up[4], up[3]
                T |= touched_points(up[1], up[3])
        if res is None:
            r8 = isd_down(V, h, eps, rng, V0, 8)
            if r8 is not None:
                res, x, kind = r8[:3], r8[3], 'down'
        if res is None:
            st['stuck'] = 1
            break
        up_step = M.rank7(res[0]) == rank + 1
        covered = up_step or (not np.any(home_matrix(h, eps) @ x) and gammas_in_lattice(V0, Qz, V, h, eps) == 49)
        V, h, eps = res
        st['up' if up_step else 'down'] += 1
        if kind != 'down':
            st[kind] = st.get(kind, 0) + 1
        okH, below = check_H(V, h, eps, H, h0), kernel_inside(M.nullspace7(V), K0)
        st['H'] += okH
        st['below'] += below
        st['uncovered'] += not covered
        st['uncovered H'] += (not covered) and okH
        if log:
            print(f"{st['up'] + st['down']:4d} {kind:10s} 7-rank {M.rank7(V)}  (H) {okH}  below {below}"
                  f"{'' if covered else '  (a down-step not covered by the theorems)'}  ({time.time() - t1:.0f}s)",
                  flush=True)
    return st


def walk_main(seed, nsteps):
    """one long mixed walk (DESCENT.md §27): a line per step, then the counts"""
    C, V0, Qz, H, h0 = setup_all()
    st = mixed_walk(V0, Qz, H, h0, np.random.default_rng(seed), nsteps, log=True)
    tot = st['up'] + st['down']
    kinds = {k: v for k, v in st.items() if k not in ('up', 'down', 'H', 'below', 'stuck', 'uncovered', 'uncovered H')}
    print(f"seed {seed}: {tot} steps, {st['up']} up, {st['down']} down, kinds {kinds}; (H) at {st['H']} and the start "
          f"below at {st['below']} of {tot} simplices; {st['uncovered']} down-steps not covered by the theorems, "
          f"(H) after {st['uncovered H']} of them" + ('; stopped: no step found' if st['stuck'] else ''))
    sys.exit(0 if st['H'] == tot == st['below'] else 1)


def main():
    if len(sys.argv) > 1 and sys.argv[1] == 'walk':
        walk_main(int(sys.argv[2]), int(sys.argv[3]))
    fast = '--fast' in sys.argv
    full = '--full' in sys.argv
    t0 = time.time()
    rng = np.random.default_rng(20261209)
    C, V0, Qz, H, h0 = setup_all()
    part_a(V0, H, h0, rng, fast)
    G = part_b(Qz, rng, fast)
    if full:
        part_b_full(G)
    part_c()
    part_d(V0, H, h0, rng, fast)
    part_e(V0, Qz, H, h0, rng, fast)
    part_f(V0, Qz, H, h0, rng, fast)
    from descent_calibration import FAILS
    print(('ALL CHECKS PASS' if not FAILS else f'{len(FAILS)} CHECKS FAILED') + f'  ({time.time() - t0:.0f}s)')
    sys.exit(1 if FAILS else 0)


if __name__ == '__main__':
    main()
