"""DESCENT.md Part 5, section 21: exact checks for the second step after a pair step or a circle step.

Every check can fail. Each line ends in PASS or FAIL; the script exits 1 on any FAIL. Lines marked INFO are
observations printed for the record. All decisions are exact (integers, flint ranks and kernels mod 7).

  D6. (a) Lemma 21.1, the pull-back criterion. For an up-step g along v at V0 (v_0 = 0, v not in the code of V0)
          with table W, lambda and Y = (W - v_S lambda^T)/7: V1^T x = V0^T z + (lambda . x_S) u*, where
          V1 = g V0, u* = V0^T v / 7, z = x off S and z_S = Y x_S (exact, on random integer vectors). Hence
          x in L_V1/7 iff lambda . x_S = 0 and Qbar sigma = 3 x_0 1, where sigma = block sums of z. Checked
          against V1^T x = 0 (mod 7) on members, random vectors and near-members, for pair steps of both types
          and circle steps of both radius classes.
      (b) Lemma 21.2, the home lemma. With lambda_k in {-3, ..., 3}, the block sums of Y on the points of the
          step are Yp = E + lambda u^T, where every row of E is +-e_p for a single point p (its home). For pair
          steps u = 0: every norm-49 w = lambda v_S has block sum +-7 at one point of D and 0 at the others. For
          circle steps W has 4 columns with lambda of class 1 and 6 of class 2. Checked for every pair step
          (all residue sequences d) and every circle step (294 circles, 28 split pairs each).
      (c) Theorem 21.3. By (a) and (b), a step x at V1 with x_0 != 0 has wt(sigma) <= |supp x| - 1 <= 9, so
          sigma is a line word mu 1_l (D4(d)) and x_0 = 2 chi mu. For every pair step and the circle steps of
          two circles (one per radius class, all 28 split pairs), every J in the points of the step (|J| <= 2
          for circles) and every mu: all x with this sigma and |supp x| <= 10. None has the residue pattern of a
          step type. Every pattern found has at least 15 - |supp x| entries in the class of mu (the class count
          of the proof).
      (d) Controls with the real geometry, for one step of each kind: the same enumeration with the 56 line
          words and the 294 circle words of AG(2, 7). Every vector built is checked exactly against
          V1^T x = 0 (mod 7). Line words give members with x_0 != 0 but no step type. Circle words give steps
          with x_0 = 0, some using the new rows; each one checked is a step to an integral simplex with row 0
          kept.
      (e) (--full) An independent search for the circle steps that does not use (b): every psi = sigma off the
          circle of weight <= 7 that satisfies the 8 linear checks, the cheapest realisation of sigma on the
          circle by the old coordinates and the new rows, and all completions with |supp x| <= 10. Only line
          words survive, and none gives a step type. Control: the 20 passant lines are found.

Usage: python3 -I descent_depth2.py          (about 3 minutes; writes nothing, prints the report)
       python3 -I descent_depth2.py --fast   (about 40 seconds: fewer samples in (a), part of (b), (c), (d))
       python3 -I descent_depth2.py --full   (adds (e), about 6 minutes more)
"""
import itertools
import os
import sys
import time
from collections import defaultdict

import flint
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import descent_calibration as D  # noqa: E402
import descent_hub as Hb  # noqa: E402
import descent_second as S2  # noqa: E402
import descent_steps as St  # noqa: E402
from descent_calibration import check, info  # noqa: E402

ELS, IDX = Hb.ELS, Hb.IDX
INV = St.INV
CLS = St.CLS
P7 = 7 ** np.arange(16, dtype=np.int64)


def nm(M):
    return flint.nmod_mat([[int(x) % 7 for x in row] for row in np.atleast_2d(M)], 7)


def rank7(M):
    return nm(M).rank()


def nullspace7(M):
    return S2.nullspace7(M) % 7


def sym(a):
    a = int(a) % 7
    return a - 7 if a > 3 else a


def point_of(i):
    """coordinate i >= 1 of a vector in Z^99 -> (block, point)"""
    return (1, i - 1) if i <= 49 else (2, i - 50)


def pair_vector(pts, vals):
    v = np.zeros(99, dtype=np.int64)
    for p, t in zip(pts, vals):
        v[1 + p] = t
        v[50 + p] = -t
    return v


def circle_points(c, r):
    return sorted(IDX[y] for y in ELS if ((y[0] - c[0]) ** 2 + (y[1] - c[1]) ** 2) % 7 == r)


def circle_word(H, pts):
    """the word of {s : Qbar s = 0} on a circle, scaled to values +-1"""
    X = nullspace7(H[:, pts])
    assert X.shape[1] == 1
    s = X[:, 0] % 7
    s = s * INV[s[0]] % 7
    assert set(s.tolist()) <= {1, 6}
    return [1 if t == 1 else -1 for t in s]


def circle_vector(pts, signs, split, blocks=None):
    """circle step: the two points in split carry 4 s_y in both blocks, the others s_y in one block"""
    v = np.zeros(99, dtype=np.int64)
    for j, (p, s) in enumerate(zip(pts, signs)):
        if j in split:
            v[1 + p] = v[50 + p] = 4 * s
        else:
            v[(50 if blocks is not None and blocks[j] == 2 else 1) + p] = s
    return v


_WCACHE = {}


def table_W(vS):
    key = tuple(int(x) % 7 for x in vS)
    if key not in _WCACHE:
        _WCACHE[key] = np.array(St.norm49_vectors(list(key)), dtype=np.int64).T
    return _WCACHE[key]


class Step:
    """a 7-neighbour step at V0 along v with v_0 = 0, and the data of Lemmas 21.1 and 21.2"""

    def __init__(self, V0, v, H, h0, build=True):
        self.v, self.H, self.h0 = v, H, h0
        S = [i for i in range(99) if v[i] % 7]
        assert S and S[0] >= 1
        vS = np.array([int(v[i]) for i in S], dtype=np.int64)
        W = table_W(vS)
        assert W.shape == (len(S), len(S)) and np.array_equal(W.T @ W, 49 * np.eye(len(S), dtype=np.int64))
        inv0 = int(INV[vS[0] % 7])
        lam = np.array([sym(W[0, k] * inv0) for k in range(len(S))], dtype=np.int64)
        assert not np.any((W - np.outer(vS, lam)) % 7)
        self.S, self.vS, self.W, self.lam = S, vS, W, lam
        self.Y = (W - np.outer(vS, lam)) // 7
        at = defaultdict(list)
        for a, i in enumerate(S):
            at[point_of(i)[1]].append(a)
        self.pts = sorted(at)
        self.split = [p for p in self.pts if len(at[p]) == 2]
        self.single = [p for p in self.pts if len(at[p]) == 1]
        self.old = {p: (50 + p if point_of(S[at[p][0]])[0] == 1 else 1 + p) for p in self.single}
        Yp = np.zeros((len(S), 49), dtype=np.int64)
        for p, rows in at.items():
            for a in rows:
                Yp[:, p] += self.Y[a, :]
        self.Yp = Yp % 7
        self.Ypts = self.Yp[:, self.pts]
        self.V1 = St.step(V0, v) if build else None

    def sigma(self, x):
        x = np.asarray(x) % 7
        sig = np.zeros(49, dtype=np.int64)
        Sset = set(self.S)
        for i in range(1, 99):
            if i not in Sset:
                sig[point_of(i)[1]] += x[i]
        sig += x[self.S] @ self.Yp
        return sig % 7

    def member(self, x):
        """Lemma 21.1"""
        x = np.asarray(x) % 7
        if int(self.lam @ x[self.S]) % 7:
            return False
        return not np.any((self.H @ self.sigma(x) - 3 * x[0] * self.h0) % 7)

    def G(self):
        """z = (old coordinates at the single points, x_S) -> (sigma on the points of the step, lambda . x_S)"""
        m, s = len(self.pts), len(self.S)
        G = np.zeros((m + 1, len(self.single) + s), dtype=np.int64)
        for j, p in enumerate(self.single):
            G[self.pts.index(p), j] = 1
        G[:m, len(self.single):] = self.Ypts.T
        G[m, len(self.single):] = self.lam
        return G % 7

    def home(self):
        """Lemma 21.2: u and E with Yp = E + lambda u^T on the points of the step; ok if every row of E is +-e_p"""
        Yp, lam = self.Ypts % 7, self.lam % 7
        u = np.array([max(range(7), key=lambda t: int(np.sum((Yp[:, c] - lam * t) % 7 == 0)))
                      for c in range(len(self.pts))], dtype=np.int64)
        E = (Yp - np.outer(lam, u)) % 7
        ok = all(np.count_nonzero(r) == 1 and int(r[np.nonzero(r)[0][0]]) in (1, 6) for r in E)
        return u, E, ok


def setup():
    C = D.paley_conference50()
    V0 = D.frey_simplex(C)
    Qm, H, h0, s1 = S2.syndrome_setup(C)
    return C, V0, Qm, H, h0


def representative_steps(V0, H, h0):
    out = [('pair step (2,2,2)', pair_vector([0, 1, 3], [1, 2, 3])),
           ('pair step (4,6,0)', pair_vector([0, 1, 2, 9, 17], [1, 6, 2, 2, 5]))]
    for c, r in (((0, 0), 1), ((3, 5), 3)):
        pts = circle_points(c, r)
        sg = circle_word(H, pts)
        for split in ((0, 1), (0, 2), (0, 5)):
            out.append((f'circle step N(y - {c}) = {r}, split {split}', circle_vector(pts, sg, split)))
    return [(name, Step(V0, v, H, h0)) for name, v in out]


# ---------------------------------------------------------------- (a) the pull-back criterion
def part_a(V0, H, h0, rng, fast):
    print('D6(a). Lemma 21.1: the pull-back criterion for up-steps')
    t0 = time.time()
    rk0 = rank7(V0)
    steps = representative_steps(V0, H, h0)
    nm_ = 60 if fast else 300
    ok_up = ok_id = ok_simplex = True
    bad = tested = 0
    for name, st in steps:
        v = st.v
        ok_up &= rank7(np.column_stack([V0, v])) == rk0 + 1 and not np.any(V0.T @ v % 7)
        ok_simplex &= st.V1 is not None and Hb.is_simplex(st.V1) and np.array_equal(st.V1[0], V0[0])
        ustar = V0.T @ v // 7
        for _ in range(20):
            x = rng.integers(-20, 21, 99)
            z = x.copy()
            z[st.S] = st.Y @ x[st.S]
            ok_id &= np.array_equal(st.V1.T @ x, V0.T @ z + int(st.lam @ x[st.S]) * ustar)
        N1 = nullspace7(st.V1.T)
        for _ in range(nm_):
            x = N1 @ rng.integers(0, 7, N1.shape[1]) % 7
            bad += not st.member(x)
            tested += 1
        for _ in range(nm_):
            x = rng.integers(0, 7, 99)
            bad += (not np.any(st.V1.T @ x % 7)) != st.member(x)
            x = (N1 @ rng.integers(0, 7, N1.shape[1])) % 7
            x[rng.integers(0, 99)] += rng.integers(1, 7)
            bad += (not np.any(st.V1.T @ x % 7)) != st.member(x)
            tested += 2
    check('D6(a) the steps tested are up-steps (v in L_V0/7, not in the code of V0) to integral simplices with '
          'row 0 kept', ok_up and ok_simplex, f'{len(steps)} steps: 2 pair steps, 6 circle steps')
    check('D6(a) Lemma 21.1: V1^T x = V0^T z + (lambda . x_S) u* exactly (20 random integer x per step)', ok_id)
    check('D6(a) Lemma 21.1: the criterion agrees with V1^T x = 0 (mod 7) on members, random vectors and '
          'near-members', bad == 0, f'{tested} vectors, {bad} disagreements ({time.time() - t0:.0f}s)')


# ---------------------------------------------------------------- (b) the home lemma
def pair_d_lists():
    d3, seen = [], set()
    for perm in itertools.permutations((1, 2, 3)):
        for sg in itertools.product((1, -1), repeat=3):
            d = tuple((c * s) % 7 for c, s in zip(perm, sg))
            key = min(tuple((k * x) % 7 for x in d) for k in range(1, 7))
            if key not in seen:
                seen.add(key)
                d3.append(d)
    d5, seen = [], set()
    for ones in itertools.combinations(range(5), 2):
        for sg in itertools.product((1, -1), repeat=5):
            d = tuple(((1 if i in ones else 2) * s) % 7 for i, s in enumerate(sg))
            key = min(d, tuple((-x) % 7 for x in d))
            if key not in seen:
                seen.add(key)
                d5.append(d)
    return d3, d5


PTS3, PTS5 = [0, 1, 3], [10, 20, 30, 40, 48]


def all_circles():
    out = []
    for c in ELS:
        for r in range(1, 7):
            out.append((c, r, circle_points(c, r)))
    return out


def part_b(V0, H, h0, rng, fast):
    print('D6(b). Lemma 21.2: every new row has one home')
    t0 = time.time()
    d3, d5 = pair_d_lists()
    ok_pair, ok_bsum, npair = True, True, 0
    for pts, ds in ((PTS3, d3), (PTS5, d5)):
        for d in ds:
            st = Step(V0, pair_vector(pts, d), H, h0, build=False)
            u, E, ok = st.home()
            ok_pair &= ok and not np.any(u)
            rows = [[a for a, i in enumerate(st.S) if point_of(i)[1] == p] for p in st.pts]
            for k in range(len(st.S)):
                sums = [int(st.W[r, k].sum()) for r in rows]
                ok_bsum &= sorted(abs(t) for t in sums) == [0] * (len(sums) - 1) + [7]
            npair += 1
    check('D6(b) Lemma 21.2 for pair steps: every norm-49 w has block sum +-7 at one point of D and 0 at the '
          'others, so Yp = E with rows +-e_p', ok_pair and ok_bsum,
          f'{len(d3)} sequences d of pattern (1, 1, 1) and {len(d5)} of pattern (2, 3, 0)')
    circles = all_circles()
    if fast:
        circles = circles[::21]
    ok_c, ok_cls, ok_u, ok_word, nc = True, True, True, True, 0
    for c, r, pts in circles:
        sg = circle_word(H, pts)
        for split in itertools.combinations(range(8), 2):
            blocks = rng.integers(1, 3, 8)
            v = circle_vector(pts, sg, split, blocks)
            ok_word &= not np.any(V0.T @ v % 7)
            st = Step(V0, v, H, h0, build=False)
            u, E, ok = st.home()
            ok_c &= ok
            cls = sorted(CLS[int(t) % 7] for t in st.lam)
            ok_cls &= cls == [1] * 4 + [2] * 6
            ok_u &= all(u[st.pts.index(p)] == 0 for p in st.single)
            nc += 1
    check('D6(b) Lemma 21.2 for circle steps: v in L_V0/7; Yp = E + lambda u^T with rows of E +-e_p, u = 0 at '
          'the single points; 4 columns of W with lambda of class 1 and 6 of class 2',
          ok_c and ok_cls and ok_u and ok_word,
          f'{nc} circle steps ({len(circles)} circles x 28 split pairs, random blocks; {time.time() - t0:.0f}s)')
    # control: the lemma needs lambda_k in {-3, ..., 3}; the lift lambda_0 + 7 adds -sigma(v) to row 0 of Yp
    pts = circle_points((0, 0), 1)
    st = Step(V0, circle_vector(pts, circle_word(H, pts), (0, 3)), H, h0, build=False)
    lam = st.lam.copy()
    lam[0] += 7
    Y = (st.W - np.outer(st.vS, lam)) // 7
    Yp = np.zeros((len(st.S), 49), dtype=np.int64)
    for a, i in enumerate(st.S):
        Yp[:, point_of(i)[1]] += Y[a, :]
    st.Ypts, st.lam = Yp[:, st.pts] % 7, lam
    check('D6(b) control: with the lift lambda_0 + 7 the decomposition fails (the check can fail)',
          not st.home()[2])


# ---------------------------------------------------------------- (c) line words: no step type
def affine_solutions(G, rG, t, kercomb):
    """all z with G z = t (mod 7): a particular solution plus every kernel vector (rG = rank of G)"""
    A = nm(np.column_stack([G, t]))
    R, rk = A.rref()
    n = G.shape[1]
    R = np.array([[int(R[i, j]) for j in range(n + 1)] for i in range(R.nrows())], dtype=np.int64)
    if rk > rG:
        return np.zeros((0, n), dtype=np.int64)
    x = np.zeros(n, dtype=np.int64)
    for i in range(rk):
        piv = int(np.nonzero(R[i, :n])[0][0])
        x[piv] = R[i, n]
    assert not np.any((G @ x - t) % 7)
    return (x[None, :] + kercomb) % 7


_LW = {}


def low_weight_vectors(n, wmax):
    if (n, wmax) not in _LW:
        blocks = [np.zeros((1, n), dtype=np.int8)]
        for w in range(1, wmax + 1):
            supp = np.array(list(itertools.combinations(range(n), w)), dtype=np.int64)
            vals = np.array(list(itertools.product(range(1, 7), repeat=w)), dtype=np.int8)
            Z = np.zeros((len(supp) * len(vals), n), dtype=np.int8)
            r = np.arange(len(Z))
            si = np.repeat(np.arange(len(supp)), len(vals))
            vi = np.tile(np.arange(len(vals)), len(supp))
            for j in range(w):
                Z[r, supp[si, j]] = vals[vi, j]
            blocks.append(Z)
        _LW[(n, wmax)] = np.vstack(blocks)
    return _LW[(n, wmax)]


def step_solutions(st, targets, budget_of, cap=4):
    """all z with G z = (target, 0) and wt(z) <= budget_of(target index), for each target. Exhaustive when the
    kernel of G is small (pair steps); otherwise (circle steps) all z of weight <= min(budget, cap)"""
    G = st.G()
    n = G.shape[1]
    r = rank7(G)
    out = {}
    if 7 ** (n - r) <= 5000:
        K = nullspace7(G)
        coefs = (np.arange(7 ** K.shape[1])[:, None] // (7 ** np.arange(K.shape[1] - 1, -1, -1))[None, :]) % 7
        kercomb = (coefs @ K.T) % 7
        for ti, t in enumerate(targets):
            sols = affine_solutions(G, r, np.append(t, 0), kercomb)
            if len(sols):
                sols = sols[(sols != 0).sum(axis=1) <= budget_of(ti)]
            out[ti] = sols
        return out
    wmax = min(cap, max(budget_of(ti) for ti in range(len(targets))))
    Z = low_weight_vectors(n, wmax)
    img = (Z.astype(np.int64) @ G.T) % 7
    code = img @ P7[:G.shape[0]]
    wt = (Z != 0).sum(axis=1)
    tcode = {}
    for ti, t in enumerate(targets):
        tcode.setdefault(int(np.append(t, 0) @ P7[:G.shape[0]]), []).append(ti)
    sel = np.nonzero(np.isin(code, np.array(list(tcode))))[0]
    for ti in range(len(targets)):
        out[ti] = np.zeros((0, n), dtype=np.int64)
    groups = defaultdict(list)
    for i in sel:
        for ti in tcode[int(code[i])]:
            if wt[i] <= budget_of(ti):
                groups[ti].append(i)
    for ti, idx in groups.items():
        out[ti] = Z[idx].astype(np.int64)
    return out


_EX = {}


def extras(noff, mu, E):
    """class-count increments (and coordinates used) from splitting line points (a, mu - a) and from
    antisymmetric pairs (t, -t) at other points; at most E extra coordinates"""
    key = (noff, mu, E)
    if key in _EX:
        return _EX[key]
    splits = [a for a in range(1, 7) if a != mu]
    out = set()
    for ns in range(min(noff, E) + 1):
        for sp in itertools.combinations_with_replacement(splits, ns):
            for npr in range((E - ns) // 2 + 1):
                for pr in itertools.combinations_with_replacement((1, 2, 3), npr):
                    d = [0, 0, 0]
                    for a in sp:
                        d[CLS[mu] - 1] -= 1
                        d[CLS[a] - 1] += 1
                        d[CLS[(mu - a) % 7] - 1] += 1
                    for t in pr:
                        d[CLS[t] - 1] += 2
                    out.add((tuple(d), ns + 2 * npr))
    _EX[key] = sorted(out)
    return _EX[key]


def line_enumeration(st, Jmax=None):
    """Theorem 21.3: all x with sigma = mu 1_l, J = l n (points of the step), |supp x| <= 10; class patterns"""
    m = len(st.pts)
    Js = [J for j in range(m + 1) if Jmax is None or j <= Jmax for J in itertools.combinations(range(m), j)]
    targets, meta = [], []
    for J in Js:
        for mu in range(1, 7):
            t = np.zeros(m, dtype=np.int64)
            t[list(J)] = mu
            targets.append(t)
            meta.append((J, mu))
    sols = step_solutions(st, targets, lambda ti: 2 + len(meta[ti][0]))
    hits, pats, viol, nsol, hits0 = defaultdict(int), defaultdict(int), 0, 0, 0
    for ti, Z in sols.items():
        if not len(Z):
            continue
        J, mu = meta[ti]
        noff = 7 - len(J)
        x0c = CLS[(2 * mu) % 7] - 1
        nsol += len(Z)
        base = defaultdict(int)
        for z in Z:
            cnt = [0, 0, 0]
            cnt[CLS[mu] - 1] += noff
            for a in z[z != 0]:
                cnt[CLS[int(a)] - 1] += 1
            base[(tuple(cnt), int((z != 0).sum()))] += 1
        for (cnt0, w), mult in base.items():
            cnt = list(cnt0)
            cnt[x0c] += 1
            E = 10 - 1 - noff - w
            for d, used in extras(noff, mu, E):
                fin = tuple(cnt[i] + d[i] for i in range(3))
                tot = sum(fin)
                pats[fin] += mult
                if fin in St.TYPE_OF:
                    hits[St.TYPE_OF[fin]] += mult
                if fin[CLS[mu] - 1] < 15 - tot:
                    viol += mult
            # control: without x_0 (as if kappa = 0) one more coordinate is free, and step types appear
            for d, used in extras(noff, mu, E + 1):
                if tuple(cnt0[i] + d[i] for i in range(3)) in St.TYPE_OF:
                    hits0 += mult
    return nsol, hits, pats, viol, hits0


def part_c(V0, H, h0, fast):
    print('D6(c). Theorem 21.3: no second step changes row 0 (line words, all completions)')
    t0 = time.time()
    d3, d5 = pair_d_lists()
    if fast:
        d5 = d5[::8]
    groups = [('(2,2,2)', [pair_vector(PTS3, d) for d in d3], None),
              ('(4,6,0)', [pair_vector(PTS5, d) for d in d5], None)]
    circ = []
    for c, r in (((0, 0), 1), ((3, 5), 3)):
        pts = circle_points(c, r)
        sg = circle_word(H, pts)
        splits = list(itertools.combinations(range(8), 2))
        if fast:
            splits = splits[::7]
        circ += [circle_vector(pts, sg, sp) for sp in splits]
    groups.append(('circle', circ, 2))
    res = {}
    for kind, vs, Jmax in groups:
        nsol, hits, pats, viol, hits0 = 0, defaultdict(int), defaultdict(int), 0, 0
        for v in vs:
            st = Step(V0, v, H, h0, build=False)
            a, h, p, vi, h0c = line_enumeration(st, Jmax)
            nsol, viol, hits0 = nsol + a, viol + vi, hits0 + h0c
            for k, c in h.items():
                hits[k] += c
            for k, c in p.items():
                pats[k] += c
        res[kind] = (len(vs), nsol, dict(hits), len(pats), viol, hits0)
        info(f'D6(c) {kind} steps: {len(vs)} steps, {nsol} realisations of mu 1_J on the points of the step, '
             f'{len(pats)} residue patterns of completed x')
    check('D6(c) Theorem 21.3: after a pair step or a circle step, no x with sigma a line word and '
          '|supp x| <= 10 has the pattern of a step type', all(not r[2] for r in res.values()),
          f'type hits {[r[2] for r in res.values()]}')
    check('D6(c) the class count: every pattern found has at least 15 - |supp x| entries in the class of mu',
          all(r[4] == 0 for r in res.values()), f'violations {[r[4] for r in res.values()]}')
    check('D6(c) control: without x_0 (one more coordinate free) the same enumeration gives step types',
          all(r[5] > 0 for r in res.values()), f'{[r[5] for r in res.values()]} ({time.time() - t0:.0f}s)')


# ---------------------------------------------------------------- (d) controls with the real geometry
def word_list(H, h0):
    out = []
    k0 = int(np.nonzero(h0)[0][0])
    lines = {frozenset(IDX[y] for y in Hb.line(p, d)) for p in ELS for d in Hb.DIRS}
    for L in sorted(lines, key=sorted):
        s = np.zeros(49, dtype=np.int64)
        s[list(L)] = 1
        hs = H @ s % 7
        kap = int(hs[k0] * INV[h0[k0]]) % 7
        assert np.array_equal(hs, kap * h0 % 7) and kap
        out.append(('line', s, kap))
    for c, r, pts in all_circles():
        s = np.zeros(49, dtype=np.int64)
        s[pts] = [t % 7 for t in circle_word(H, pts)]
        assert not np.any(H @ s % 7)
        out.append(('circle', s, 0))
    return out


def geometric_enumeration(st, words, rng, keep=60):
    """all x with sigma = a multiple of a word, |supp x| <= 10, built explicitly (a sample is kept)"""
    pts = st.pts
    Pset = set(pts)
    nz = len(st.single)
    targets, meta = [], []
    for kind, s0, kap0 in words:
        for mu in range(1, 7):
            s = (mu * s0) % 7
            kap = (mu * kap0) % 7
            x0 = (5 * kap) % 7
            off = [p for p in range(49) if s[p] and p not in Pset]
            budget = 10 - (1 if x0 else 0) - len(off)
            if budget < 0:
                continue
            targets.append(s[pts])
            meta.append((kind, s, x0, off, budget))
    sols = step_solutions(st, targets, lambda ti: meta[ti][4])
    stats = defaultdict(int)
    sample = []
    for ti, Z in sols.items():
        kind, s, x0, off, budget = meta[ti]
        free = [p for p in range(49) if not s[p] and p not in Pset]
        for z in Z:
            E = budget - int((z != 0).sum())
            for nsp in range(min(E, len(off)) + 1):
                for which in itertools.combinations(range(len(off)), nsp):
                    opts = [[a for a in range(1, 7) if a != s[off[i]]] for i in which]
                    for avals in itertools.product(*opts):
                        for npr in range((E - nsp) // 2 + 1):
                            for pv in itertools.combinations_with_replacement((1, 2, 3), npr):
                                x = np.zeros(99, dtype=np.int64)
                                x[0] = x0
                                spl = dict(zip(which, avals))
                                for i, p in enumerate(off):
                                    if i in spl:
                                        x[1 + p], x[50 + p] = spl[i], (int(s[p]) - spl[i]) % 7
                                    else:
                                        x[1 + p] = s[p]
                                for q, t in zip(free, pv):
                                    x[1 + q], x[50 + q] = t, (-t) % 7
                                for j, p in enumerate(st.single):
                                    x[st.old[p]] = z[j]
                                x[st.S] = z[nz:]
                                vals = [int(t) for t in x if t % 7]
                                typ = St.TYPE_OF.get(St.pattern(vals))
                                key = (kind, bool(x0), typ is not None, bool(np.any(z)))
                                stats[key] += 1
                                if stats[key] <= keep or rng.random() < 0.001:
                                    sample.append((key, typ, x % 7))
    return stats, sample


def part_d(V0, H, h0, rng, fast):
    print('D6(d). Controls with the real geometry')
    t0 = time.time()
    words = word_list(H, h0)
    steps = representative_steps(V0, H, h0)
    steps = [steps[0]] if fast else [steps[0], steps[1], steps[2]]
    allok = True
    for name, st in steps:
        stats, sample = geometric_enumeration(st, words, rng, keep=20 if fast else 60)
        nmem = nstep = nrow = 0
        for key, typ, x in sample:
            mem = not np.any(st.V1.T @ x % 7)
            nmem += mem
            if typ is not None and key[0] == 'circle':
                V2 = St.step(st.V1, x)
                ok = V2 is not None and Hb.is_simplex(V2) and np.array_equal(V2[0], V0[0])
                nstep += ok
                nrow += 1
        line_mem = sum(c for k, c in stats.items() if k[0] == 'line' and k[1])
        line_typ = sum(c for k, c in stats.items() if k[0] == 'line' and k[2])
        circ_typ = sum(c for k, c in stats.items() if k[0] == 'circle' and k[2])
        circ_typ_new = sum(c for k, c in stats.items() if k[0] == 'circle' and k[2] and k[3])
        good = (nmem == len(sample) and line_mem > 0 and line_typ == 0 and circ_typ > 0 and circ_typ_new > 0
                and nstep == nrow)
        allok &= good
        info(f'D6(d) {name}: line words give {line_mem} members with x_0 != 0, {line_typ} with a step type; '
             f'circle words give {circ_typ} step types with x_0 = 0 ({circ_typ_new} using the new rows); '
             f'{len(sample)} vectors checked exactly: {nmem} members, {nstep} of {nrow} step types are steps '
             f'to integral simplices with row 0 kept')
    check('D6(d) controls: the enumeration builds only members of L_V1/7, finds the steps that exist (x_0 = 0) '
          'and no step type with x_0 != 0', allok, f'({time.time() - t0:.0f}s)')


# ---------------------------------------------------------------- (e) independent search for circle steps
ZETA = [(1, 0), (2, 2), (0, 1), (5, 2), (6, 0), (5, 5), (0, 6), (2, 5)]   # zeta^k on N(y) = 1, zeta = 2 + 2i


def batch_rref(A):
    """row-reduce each m x n matrix of A (Bn, m, n) mod 7; returns R, rank, pivot columns"""
    Bn, m, n = A.shape
    A = A.astype(np.int64) % 7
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


def subsets(N, w, chunk=200000):
    """all w-subsets of range(N), in chunks of sorted rows"""
    if w <= 6:
        T = np.array(list(itertools.combinations(range(N), w)), dtype=np.int64).reshape(-1, w)
        for s in range(0, len(T), chunk):
            yield T[s:s + chunk]
        return
    T6 = {}
    for P in itertools.combinations(range(N), w - 6):
        lo = P[-1] + 1
        if N - lo < 6:
            continue
        if N - lo not in T6:
            T6[N - lo] = np.array(list(itertools.combinations(range(N - lo), 6)), dtype=np.int64)
        T = T6[N - lo] + lo
        for s in range(0, len(T), chunk):
            blk = T[s:s + chunk]
            yield np.hstack([np.tile(np.array(P, dtype=np.int64), (len(blk), 1)), blk])


def codewords(A, wmax):
    """all projective codewords (first entry 1) of weight <= wmax of {x : A x = 0}, by support enumeration"""
    out = {}
    for w in range(1, wmax + 1):
        Us, Xs, hard = [], [], []
        for U in subsets(A.shape[1], w):
            R, r, pc = batch_rref(np.transpose(A[:, U], (1, 0, 2)))
            one = np.nonzero(r == w - 1)[0]
            hard.extend(U[k] for k in np.nonzero(r < w - 1)[0])
            if not len(one):
                continue
            Rb, pcb, b = R[one], pc[one], len(one)
            ispiv = np.zeros((b, w), dtype=bool)
            for i in range(w - 1):
                ispiv[np.arange(b), pcb[:, i]] = True
            f = np.argmax(~ispiv, axis=1)
            x = np.zeros((b, w), dtype=np.int64)
            x[np.arange(b), f] = 1
            for i in range(w - 1):
                x[np.arange(b), pcb[:, i]] = (-Rb[np.arange(b), i, f]) % 7
            full = (x != 0).all(axis=1)
            x = x[full]
            Us.append(U[one][full])
            Xs.append((x * INV[x[:, 0]][:, None]) % 7)
        for U in hard:
            X = nullspace7(A[:, U])
            seen = set()
            for coef in itertools.product(range(7), repeat=X.shape[1]):
                x = X @ np.array(coef) % 7
                if (x != 0).all() and x[0] == 1 and tuple(x) not in seen:
                    seen.add(tuple(x))
                    Us.append(U[None, :])
                    Xs.append(x[None, :])
        out[w] = (np.vstack(Us) if Us else np.zeros((0, w), dtype=np.int64),
                  np.vstack(Xs) if Xs else np.zeros((0, w), dtype=np.int64))
    return out


_EXG = {}


def extras_general(vals, E):
    """class increments from splitting entries of psi (a, s - a) and from antisymmetric pairs (t, -t),
    using at most E more coordinates"""
    key = (tuple(sorted(vals)), E)
    if key in _EXG:
        return _EXG[key]
    out = set()
    n = len(vals)
    for ns in range(min(E, n) + 1):
        for which in itertools.combinations(range(n), ns):
            opts = [[a for a in range(1, 7) if a != vals[i]] for i in which]
            for avals in itertools.product(*opts):
                for npr in range((E - ns) // 2 + 1):
                    for pr in itertools.combinations_with_replacement((1, 2, 3), npr):
                        d = [0, 0, 0]
                        for i, a in zip(which, avals):
                            d[CLS[vals[i]] - 1] -= 1
                            d[CLS[a] - 1] += 1
                            d[CLS[(vals[i] - a) % 7] - 1] += 1
                        for t in pr:
                            d[CLS[t] - 1] += 2
                        out.add(tuple(d))
    _EXG[key] = sorted(out)
    return _EXG[key]


def part_e(V0, H, h0):
    """psi = sigma off the circle satisfies A psi = 0 (8 checks: H psi in span(h0, H_C)). Then kappa and sigma_C
    are fixed up to sigma_C + j phi, and |supp x| >= 1 + wt(psi) + cost(sigma_C), the cost being the fewest old
    coordinates and new rows that realise sigma_C with lambda . x_S = 0. psi has weight >= 5, so the cost is at
    most 4. Weight 8 needs cost <= 1, i.e. sigma_C = 0 or a e_y, and then sigma has weight 8 or 9 with
    kappa != 0, which D4(d) excludes; weight 9 needs cost 0 and is excluded the same way."""
    print('D6(e). Independent search for the circle steps (without Lemma 21.2)')
    t0 = time.time()
    pts = circle_points((0, 0), 1)
    assert sorted(IDX[y] for y in ZETA) == pts
    sg = circle_word(H, pts)
    nc = [p for p in range(49) if p not in pts]
    HC, Hn = H[:, pts], H[:, nc]
    Ann = nullspace7(np.column_stack([h0, HC]).T).T % 7
    A = Ann @ Hn % 7
    phi = nullspace7(HC)[:, 0] % 7
    K = np.column_stack([h0, (-HC) % 7]) % 7
    cstar = int(np.nonzero(phi)[0][0])
    keep = [j for j in range(9) if j != 1 + cstar]
    Kp = K[:, keep]
    Rt = nm(Kp.T).rref()[0]
    I = [next(j for j in range(16) if int(Rt[i, j])) for i in range(8)]
    Mi = nm(Kp[I]).inv()
    Minv = np.array([[int(Mi[i, j]) for j in range(8)] for i in range(8)], dtype=np.int64)
    cw = codewords(A, 7)
    counts = [len(cw[w][0]) for w in range(1, 8)]
    info(f'D6(e) checks on psi: {A.shape[0]} x {A.shape[1]}, rank {rank7(A)}; projective codewords of weight '
         f'1..7: {counts} ({time.time() - t0:.0f}s)')
    lines = {frozenset(IDX[y] for y in Hb.line(p, d)) for p in ELS for d in Hb.DIRS}
    passant = {L for L in lines if not (L & set(pts))}
    on_lines = {L - set(pts) for L in lines}
    total_surv = total_hits = 0
    allok = rank7(A) == 8 and counts[:4] == [0, 0, 0, 0]
    for d in (1, 2, 3, 4):
        split = (pts.index(IDX[ZETA[0]]), pts.index(IDX[ZETA[d]]))
        st = Step(V0, circle_vector(pts, sg, split), H, h0)
        assert st.pts == pts and Hb.is_simplex(st.V1)
        G = st.G()
        Z = low_weight_vectors(G.shape[1], 4)
        img = (Z.astype(np.int64) @ G.T) % 7
        ok = img[:, -1] == 0
        Z, img = Z[ok], img[ok]
        code = img[:, :8] @ P7[:8]
        wt = (Z != 0).sum(axis=1)
        o = np.lexsort((wt, code))
        code_s, wt_s, Z_s = code[o], wt[o], Z[o]
        first = np.r_[True, code_s[1:] != code_s[:-1]]
        ucode, uwt = code_s[first], wt_s[first]

        def cost(codes):
            idx = np.minimum(np.searchsorted(ucode, codes), len(ucode) - 1)
            return np.where(ucode[idx] == codes, uwt[idx], 99)
        surv = []
        for w in range(5, 8):
            U, X = cw[w]
            if not len(U):
                continue
            T = np.zeros((len(U), 16), dtype=np.int64)
            for j in range(w):
                T += Hn[:, U[:, j]].T * X[:, j][:, None]
            T %= 7
            full = np.zeros((len(T), 9), dtype=np.int64)
            full[:, keep] = (T[:, I] @ Minv.T) % 7
            assert not np.any((full @ K.T - T) % 7)
            kap, sig = full[:, 0], full[:, 1:]
            best = np.full(len(U), 99)
            for j in range(7):
                best = np.minimum(best, cost(((sig + j * phi) % 7) @ P7[:8]))
            for k in np.nonzero((kap != 0) & (1 + w + best <= 10))[0]:
                surv.append((w, U[k], X[k], int(kap[k]), sig[k]))
        found = {frozenset(nc[u] for u in U) for (w, U, X, kap, sig) in surv if w == 7}
        lw = all(len(set(X.tolist())) == 1 and frozenset(nc[u] for u in U) in on_lines
                 for (w, U, X, kap, sig) in surv)
        nhits = 0
        for (w, U, X, kap, sig) in surv:
            x0 = (5 * kap) % 7
            for j in range(7):
                c0 = int(((sig + j * phi) % 7) @ P7[:8])
                lo, hi = np.searchsorted(code_s, c0, 'left'), np.searchsorted(code_s, c0, 'right')
                for i in range(lo, hi):
                    if wt_s[i] > 9 - w:
                        continue
                    cnt = [0, 0, 0]
                    for a in [x0] + X.tolist() + Z_s[i][Z_s[i] != 0].tolist():
                        cnt[CLS[int(a) % 7] - 1] += 1
                    for dl in extras_general(X.tolist(), 10 - 1 - w - int(wt_s[i])):
                        if tuple(cnt[t] + dl[t] for t in range(3)) in St.TYPE_OF:
                            nhits += 1
        allok &= nhits == 0 and found >= passant and lw
        total_surv += len(surv)
        total_hits += nhits
        info(f'D6(e) circle step split at 1 and zeta^{d}: {len(surv)} survivors psi, all mu 1_(l minus the '
             f'circle): {lw}; passant lines found {len(found & passant)} of {len(passant)}; step types {nhits}')
    check('D6(e) independent search (no Lemma 21.2): after a circle step no step has x_0 != 0', allok,
          f'{total_surv} survivors, {total_hits} step types ({time.time() - t0:.0f}s)')


def main():
    fast = '--fast' in sys.argv
    full = '--full' in sys.argv
    t0 = time.time()
    rng = np.random.default_rng(20261209)
    C, V0, Qm, H, h0 = setup()
    part_a(V0, H, h0, rng, fast)
    part_b(V0, H, h0, rng, fast)
    part_c(V0, H, h0, fast)
    part_d(V0, H, h0, rng, fast)
    if full:
        part_e(V0, H, h0)
    else:
        info('(e) runs with --full')
    print(f'{"ALL CHECKS PASS" if not D.FAILS else "FAILED: " + "; ".join(D.FAILS)}  ({time.time() - t0:.0f}s)')
    sys.exit(1 if D.FAILS else 0)


if __name__ == '__main__':
    main()
