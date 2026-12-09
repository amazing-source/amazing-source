"""D8: the home code and the shadow of the start (DESCENT.md Part 7).

(a) Lemma 30.1: (H) holds exactly when the home code G_h, spanned by g_q = sum_p chi(q - p) f_p - 3 e_0 (mod 7), lies
    in C_V, and G_h has dimension 16.  Compared with the syndrome test of (H) at every simplex of mixed walks.
    Control: swapping the homes of two coordinates at different points breaks both tests together.
(b) Lemma 31.3 (transport): at every step of the walks, for each q and the y_q with V y_q = g_q (mod 7) from (S), the
    new g'_q - V' y_q is a multiple phi_q lambda of the reverse step vector (mod 7).  Control: with the homes of two
    new rows swapped, it is not.
(c) Theorem 31.4: along up-walks the start stays below, (S) holds (g_q - V n_q lies in B = V ker(V0 mod 7), with
    n_q = e_0 - e_{1+q} - e_{50+q}), and C_V = B + G_h is a direct sum (Proposition 31.2).  After every up-step the
    reverse word lambda lies in B'.
(d) At the down-steps of mixed walks:
    (a) Lemma 31.1: the start stays below exactly when the word of the step lies in B.  The same rule is tested with
        later simplices of the walk as references, where both answers occur;
    (b) Proposition 32.1: (H) holds after the step exactly when all phi_q of (b) vanish;
    (c) Proposition 32.2: for reflections, phi_q = -rho_v . y_q with rho_v = V^T v / 7 at every step; at down-steps
        rho_v is orthogonal to ker(V mod 7), and pi_v(v) = 1;
    (s) no selection: every word that the down-step search finds and that gives a step to Z^99 has v_0 = 0 and the
        shape of Lemma 25.2, so the walks take every down-step they find.
(e) Observed (Conjecture 33.1): (S) and the start below at every simplex of the mixed walks.

Usage: python3 -I descent_shadow.py          (about 4 minutes; prints the report)
       python3 -I descent_shadow.py --fast   (about 10 seconds: shorter walks)
       python3 -I descent_shadow.py walk SEED NSTEPS    (one mixed walk with (S) at every simplex, a line per step;
                                                         DESCENT.md §33 uses seeds 6-8 with 200 steps)
       python3 -I descent_shadow.py break SEED NSTEPS   (a walk aimed at a weight-25 word of col(Qbar), §33 uses
                                                         seeds 1-3 with 120 steps; it stops when no step is found)
"""
import os
import sys
import time

import flint
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import descent_depth2 as M  # noqa: E402
import descent_hub as Hb  # noqa: E402
import descent_long as DL  # noqa: E402
import descent_steps as St  # noqa: E402
from descent_calibration import check  # noqa: E402

INV = St.INV
E0 = np.eye(99, dtype=np.int64)[0]
NQ = np.zeros((99, 49), dtype=np.int64)
for _q in range(49):
    NQ[0, _q], NQ[1 + _q, _q], NQ[50 + _q, _q] = 1, -1, -1


# ---------------------------------------------------------------- linear algebra mod 7
def rk(A):
    A = np.atleast_2d(A)
    return M.rank7(A) if A.size else 0


def solve7m(A, Bm):
    """X with A X = Bm (mod 7), free variables 0; None if some column has no solution"""
    A = np.atleast_2d(np.asarray(A) % 7)
    Bm = np.asarray(Bm) % 7
    if Bm.ndim == 1:
        Bm = Bm[:, None]
    n, k = A.shape[1], Bm.shape[1]
    R, rank = flint.nmod_mat(np.hstack([A, Bm]).tolist(), 7).rref()
    R = np.array([[int(R[i, j]) for j in range(n + k)] for i in range(rank)], dtype=np.int64).reshape(rank, n + k)
    X = np.zeros((n, k), dtype=np.int64)
    for i in range(rank):
        nz = np.nonzero(R[i, :n])[0]
        if len(nz) == 0:
            return None
        X[nz[0]] = R[i, n:]
    return X


def in_span(Bcols, x):
    return rk(np.column_stack([Bcols, x])) == rk(Bcols) if Bcols.size else not np.any(x % 7)


def multiple_of(r, lam):
    """phi with r = phi lam (mod 7), or None"""
    r, lam = r % 7, lam % 7
    i = int(np.nonzero(lam)[0][0])
    phi = int(r[i] * INV[lam[i]]) % 7
    return phi if not np.any((r - phi * lam) % 7) else None


# ---------------------------------------------------------------- the home code
def gmat(Qz, h, eps):
    """column q: g_q = sum_p chi(q - p) f_p - 3 e_0 (mod 7), in the frame of V"""
    S = DL.home_matrix(h, eps)
    return ((Qz @ S).T - 3 * np.outer(E0, np.ones(49, dtype=np.int64))) % 7


def shadow(V, G, K0):
    """(S): every g_q - V n_q lies in B = V ker(V0 mod 7).  Returns y_q with V y_q = g_q and y_q - n_q in ker V0, or
    None"""
    X = solve7m((V @ K0) % 7, (G - V @ NQ) % 7)
    return None if X is None else (NQ + K0 @ X) % 7


def swap_homes(h, idx, rng):
    """the homes of two coordinates of idx at different points exchanged (still two per point)"""
    idx = [int(i) for i in idx]
    for _ in range(100):
        i, j = rng.choice(idx, 2, replace=False)
        if h[i] != h[j]:
            h2 = h.copy()
            h2[i], h2[j] = h[j], h[i]
            return h2
    return None


# ---------------------------------------------------------------- steps with their data
def step_full(V, v, h, eps, V0):
    """DL.apply_step, also returning the representative vc of F_7 v that it uses and lambda (the reverse step
    vector, in the frame of V', on the support S)"""
    for c in range(1, 7):
        vc = np.array([M.sym(c * int(a)) for a in v], dtype=np.int64)
        res = DL.table_homes(vc, h, eps)
        if res is None:
            continue
        V1 = St.step(V, vc)
        if V1 is None or not Hb.is_simplex(V1) or not np.array_equal(V1[0], V0[0]):
            return None
        h1, e1 = h.copy(), eps.copy()
        for i, p in res[0].items():
            h1[i] = p
            e1[i] = res[1][i]
        return V1, h1, e1, vc, DL.reverse_vector(vc)
    return None


def is_reflection(vc):
    """the table of vc is 7I - v v^T up to the order and signs of its columns (Y a signed permutation)"""
    S = [i for i in range(99) if vc[i] % 7]
    vS = vc[S]
    W = M.table_W(vS)
    inv0 = int(INV[vS[0] % 7])
    lam = np.array([M.sym(W[0, k] * inv0) for k in range(len(S))], dtype=np.int64)
    Y = (W - np.outer(vS, lam)) // 7
    return bool(np.all(np.sum(np.abs(Y), axis=0) == 1) and np.all(np.sum(np.abs(Y), axis=1) == 1))


SEL = {'cand': 0, 'row0': 0, 'noshape': 0}


def isd_down_all(V, h, eps, rng, V0, iters):
    """descent_long.isd_down (the same random choices, the same step returned), but every candidate is examined: SEL
    counts the words that give a step to Z^99, those with v_0 != 0, and those without the shape of Lemma 25.2"""
    rank = M.rank7(V)
    cands = [w for w in DL.isd_short(DL.colbasis(V % 7), 14, iters, rng, p=2) if DL.step_type(w) is not None]
    rng.shuffle(cands)
    found = None
    for w in cands:
        w = np.array([M.sym(a) for a in w], dtype=np.int64)
        if St.step(V, w) is None:
            continue
        SEL['cand'] += 1
        if w[0] % 7:
            SEL['row0'] += 1
            continue
        res = DL.apply_step(V, w, h, eps, V0)
        if res is None:
            SEL['noshape'] += 1
        elif found is None and M.rank7(res[0]) == rank - 1:
            found = res + (w,)
    return found


def mixed_steps(V0, H, rng, nsteps, up_kinds=('p222', 'p460', 'circ', 'r620')):
    """the mixed walk of descent_long.mixed_walk: down-steps from short words of all of C_V (ISD, forced at 7-rank
    >= 28), two-line moves found exhaustively, random up-steps of the other kinds.  Yields
    (V, h, eps, (V', h', eps', vc, lambda), up, kind) for each step"""
    V, (h, eps), T = V0.copy(), DL.start_homes(), set()
    n = 0
    while n < nsteps:
        rank = M.rank7(V)
        cand, kind = None, None
        if rank > 18 and (rank >= 28 or rng.random() < 0.4):
            r4 = isd_down_all(V, h, eps, rng, V0, 4)
            if r4 is not None:
                cand, kind = r4[3], 'down'
        if cand is None and rng.random() < 0.5:
            for _ in range(40):
                for y in DL.two_line_members(V, h, eps, rng):
                    if DL.apply_step(V, y, h, eps, V0) is not None:
                        cand, kind = y, 'line2'
                        break
                if cand is not None:
                    break
        if cand is None:
            up = DL.random_up_step(V, h, eps, rng, H, V0, list(up_kinds), tries=40000, touched=T, must=False)
            if up is not None:
                cand, kind = up[3], up[4]
        if cand is None:
            r8 = isd_down_all(V, h, eps, rng, V0, 8)
            if r8 is not None:
                cand, kind = r8[3], 'down'
        if cand is None:
            return
        res = step_full(V, cand, h, eps, V0)
        T |= DL.touched_points(res[1], res[3])
        up = M.rank7(res[0]) == rank + 1
        yield V, h, eps, res, up, kind
        V, h, eps = res[:3]
        n += 1


# ---------------------------------------------------------------- the checks
def parts_abde(V0, Qz, H, h0, rng, fast):
    print('D8(a), (b), (d), (e). Lemmas 30.1, 31.1, 31.3, Propositions 32.1, 32.2, and observed, along mixed walks')
    t0 = time.time()
    K0 = M.nullspace7(V0)
    walks, length = (1, 30) if fast else (4, 80)
    st = dict.fromkeys(['simp', 'Hagree', 'dim16', 'ctrlH', 'steps', 'line', 'ctrl', 'down', 'Bagree', 'refs',
                        'refs_in', 'refs_out', 'Hphi', 'refl', 'reflphi', 'refldown', 'pi1', 'S', 'below',
                        'Sx', 'up', 'phi_up'], 0)
    sel0 = dict(SEL)
    G0 = gmat(Qz, *DL.start_homes())
    st['Hagree'] += DL.check_H(V0, *DL.start_homes(), H, h0) and rk(np.hstack([V0, G0])) == rk(V0)
    st['simp'] += 1
    for _ in range(walks):
        refs = [K0]
        for k, (V, h, eps, res, up, kind) in enumerate(mixed_steps(V0, H, rng, length)):
            V1, h1, e1, vc, lam = res
            S = [i for i in range(99) if vc[i] % 7]
            G, G1 = gmat(Qz, h, eps), gmat(Qz, h1, e1)
            # (a) at the new simplex: syndrome test of (H) against G_h in C_V, and the control
            hA = DL.check_H(V1, h1, e1, H, h0)
            hB = rk(np.hstack([V1, G1])) == rk(V1)
            st['simp'] += 1
            st['Hagree'] += hA == hB
            st['dim16'] += rk(G1) == 16
            h2 = swap_homes(h1, range(1, 99), rng)
            st['ctrlH'] += (not DL.check_H(V1, h2, e1, H, h0)) and rk(np.hstack([V1, gmat(Qz, h2, e1)])) > rk(V1)
            # (b) the transport identity, with y_q from (S) at V
            Y = shadow(V, G, K0)
            if Y is None:
                Y = solve7m(V, G)
            R = (G1 - V1 @ Y) % 7
            phis = [multiple_of(R[:, q], lam) for q in range(49)]
            st['steps'] += 1
            st['line'] += all(p is not None for p in phis)
            h3 = swap_homes(h1, S, rng)
            if h3 is not None:
                R3 = (gmat(Qz, h3, e1) - V1 @ Y) % 7
                st['ctrl'] += any(multiple_of(R3[:, q], lam) is None for q in range(49))
            else:
                st['ctrl'] += 1
            if up:
                st['up'] += 1
                st['phi_up'] += any(p for p in phis if p is not None)
            # (c) reflections: phi_q = -rho_v . y_q at every step
            if is_reflection(vc):
                st['refl'] += 1
                rho = (V.T @ vc) // 7
                st['reflphi'] += all(phis[q] is not None and (phis[q] + int(rho @ Y[:, q])) % 7 == 0
                                     for q in range(49))
            if not up:
                # (d)(a) the start stays below exactly when the word lies in B; also for other references
                st['down'] += 1
                KV, KV1 = M.nullspace7(V), M.nullspace7(V1)
                for j, KR in enumerate(refs):
                    if not DL.kernel_inside(KV, KR):
                        continue
                    pred = in_span((V @ KR) % 7, vc)
                    actual = DL.kernel_inside(KV1, KR)
                    if j == 0:
                        st['Bagree'] += pred == actual
                    else:
                        st['refs'] += 1
                        st['refs_in' if pred else 'refs_out'] += pred == actual
                # (d)(b) (H) after the step exactly when every phi_q vanishes
                st['Hphi'] += hA == all(p == 0 for p in phis)
                if is_reflection(vc):
                    st['refldown'] += 1
                    yv = solve7m(V, vc)
                    rho = (V.T @ vc) // 7
                    st['pi1'] += (yv is not None and int(rho @ yv[:, 0]) % 7 == 1
                                  and not np.any((rho @ KV) % 7))
            # (e) observed: (S) and the start below at the new simplex
            Y1 = shadow(V1, G1, K0)
            st['S'] += Y1 is not None
            st['below'] += DL.kernel_inside(M.nullspace7(V1), K0)
            st['Sx'] += not np.any((G1 - V1 @ NQ) % 7)
            if k % 10 == 9 and len(refs) < 6:
                refs.append(M.nullspace7(V1))
    n = st['simp']
    check('D8(a) (H) by the syndrome test agrees with "G_h lies in C_V" at every simplex, and dim G_h = 16',
          st['Hagree'] == n and st['dim16'] == n - 1, f"{n} simplices")
    check('D8(a) control: with the homes of two coordinates swapped, both tests fail', st['ctrlH'] == n - 1,
          f"{st['ctrlH']} of {n - 1}")
    check('D8(b) transport: g\'_q - V\' y_q is a multiple of lambda at every step, for all 49 q',
          st['line'] == st['steps'], f"{st['steps']} steps; at {st['phi_up']} of the {st['up']} up-steps some "
          f"multiple is nonzero for the y_q chosen")
    check('D8(b) control: with the homes of two new rows swapped, it is not', st['ctrl'] == st['steps'],
          f"{st['ctrl']} of {st['steps']}")
    check('D8(d)(a) at every down-step: the start stays below exactly when the word lies in B',
          st['Bagree'] == st['down'] > 0, f"{st['down']} down-steps")
    check('D8(d)(a) the same rule with later simplices as references (both answers occur)',
          st['refs'] == st['refs_in'] + st['refs_out'] and st['refs_out'] > 0,
          f"{st['refs']} tests, the rule agreed in all {st['refs_in'] + st['refs_out']}")
    check('D8(d)(b) (H) after a down-step exactly when every phi_q vanishes', st['Hphi'] == st['down'],
          f"{st['Hphi']} of {st['down']}")
    check('D8(d)(c) reflections: phi_q = -rho_v . y_q at every step; at down-steps rho_v kills ker V and pi_v(v) = 1',
          st['reflphi'] == st['refl'] > 0 and st['pi1'] == st['refldown'] > 0,
          f"{st['refl']} reflection steps, {st['refldown']} of them down")
    nc, n0, ns = (SEL[k] - sel0[k] for k in ('cand', 'row0', 'noshape'))
    check('D8(d)(s) no selection: every word found by the down-step search that gives a step has v_0 = 0 and the '
          'shape of Lemma 25.2', nc > 0 and n0 == ns == 0, f"{nc} words")
    check('D8(e) observed: (S) and the start below at every simplex of the mixed walks',
          st['S'] == st['below'] == n - 1, f"{n - 1} simplices; g_q = V n_q (mod 7) for every q at {st['Sx']} of "
          f"them ({time.time() - t0:.0f}s)")
    return st


def part_c(V0, Qz, H, h0, rng, fast):
    print('D8(c). Theorem 31.4: up-walks keep the start below, (S), and C_V = B + G_h')
    t0 = time.time()
    K0 = M.nullspace7(V0)
    kinds = ['p222', 'p460', 'r620', 'r1400', 'circ', 'circ', 'line2']
    walks, length = (2, 8) if fast else (6, 16)
    n = okS = okSum = okLam = okBelow = 0
    for _ in range(walks):
        V, (h, eps), T = V0.copy(), DL.start_homes(), set()
        for _ in range(length):
            up = DL.random_up_step(V, h, eps, rng, H, V0, kinds, touched=T, must=False)
            if up is None:
                break
            res = step_full(V, up[3], h, eps, V0)
            T |= DL.touched_points(res[1], res[3])
            V, h, eps, vc, lam = res
            n += 1
            G = gmat(Qz, h, eps)
            Bm = (V @ K0) % 7
            okBelow += DL.kernel_inside(M.nullspace7(V), K0)
            okS += shadow(V, G, K0) is not None
            r, rB, rG = rk(V), rk(Bm), rk(G)
            okSum += rB == r - 16 and rG == 16 and rk(np.hstack([Bm, G])) == r
            okLam += in_span(Bm, lam)
    check('D8(c) along up-walks: the start below, (S), C_V = B + G_h (dimensions r - 16 and 16), and lambda in B\'',
          n > 0 and okS == okSum == okLam == okBelow == n, f'{n} up-steps ({time.time() - t0:.0f}s)')


# ---------------------------------------------------------------- one walk, a line per simplex
def walk_main(seed, nsteps):
    C, V0, Qz, H, h0 = DL.setup_all()
    K0 = M.nullspace7(V0)
    rng = np.random.default_rng(seed)
    t0 = time.time()
    cnt = {'n': 0, 'H': 0, 'S': 0, 'below': 0, 'sum': 0, 'up': 0, 'down': 0}
    print(f'=== descent_shadow.py walk {seed} {nsteps}')
    for V, h, eps, res, up, kind in mixed_steps(V0, H, rng, nsteps):
        V1, h1, e1, vc, lam = res
        G1 = gmat(Qz, h1, e1)
        Bm = (V1 @ K0) % 7
        okH = DL.check_H(V1, h1, e1, H, h0)
        okS = shadow(V1, G1, K0) is not None
        below = DL.kernel_inside(M.nullspace7(V1), K0)
        r = rk(V1)
        dsum = rk(np.hstack([Bm, G1])) == r and rk(Bm) == r - 16
        nx = int(np.sum(np.any((G1 - V1 @ NQ) % 7, axis=0)))
        sig = int(np.count_nonzero(DL.home_matrix(h, eps) @ vc % 7))
        for key, val in (('n', 1), ('H', okH), ('S', okS), ('below', below), ('sum', dsum)):
            cnt[key] += val
        cnt['up' if up else 'down'] += 1
        label = kind if up or kind == 'down' else 'd-' + kind
        print(f"{cnt['n']:4d} {label:7s} sigma-wt {sig:2d} 7-rank {r}  (H) {okH}  (S) {okS}  below {below}  "
              f"B+G_h direct {dsum}  g_q != V n_q for {nx} q  ({time.time() - t0:.0f}s)", flush=True)
    tot = cnt['n']
    print(f"seed {seed}: {tot} steps, {cnt['up']} up, {cnt['down']} down; (H) at {cnt['H']}, (S) at {cnt['S']}, the "
          f"start below at {cnt['below']}, C_V = B + G_h at {cnt['sum']} of {tot} simplices; the down-step search "
          f"found {SEL['cand']} words that give a step, {SEL['row0']} with v_0 != 0, {SEL['noshape']} without the "
          f"shape of Lemma 25.2")
    ok = cnt['H'] == cnt['S'] == cnt['below'] == cnt['sum'] == tot and SEL['row0'] == SEL['noshape'] == 0
    sys.exit(0 if ok else 1)


# ---------------------------------------------------------------- a walk aimed at a weight-25 word
def break_main(seed, nsteps, pdown=0.3):
    """Steps concentrated on the support of a weight-25 word of col(Qbar) (three concentric circles and their
    centre): circle steps on those circles and on circles meeting the support in >= 6 points, two-line moves
    through the centre, pair steps on support points.  At each simplex: the start below, (H), (S), and the lightest
    word of C_V outside B that information-set decoding finds (weight <= 30; a search, proves nothing)"""
    C, V0, Qz, H, h0 = DL.setup_all()
    K0 = M.nullspace7(V0)
    rng = np.random.default_rng(seed)
    cen = Hb.ELS[int(rng.integers(49))]
    radii = sorted(int(x) for x in rng.choice(np.arange(1, 7), 3, replace=False))
    allc = M.all_circles()
    conc = [pts for (c, r, pts) in allc if tuple(c) == tuple(cen) and r in radii]
    target = {Hb.IDX[tuple(cen)]} | {p for pts in conc for p in pts}
    fam = [pts for (c, r, pts) in allc if len(set(pts) & target) >= 6]
    famw = [(pts, M.circle_word(H, pts)) for pts in fam]
    concw = [(pts, M.circle_word(H, pts)) for pts in conc]
    lines_c = [(Hb.line(cen, d), d) for d in Hb.DIRS]
    print(f'=== descent_shadow.py break {seed} {nsteps}')
    print(f'centre {cen}, radii {radii}, |target| = {len(target)}, {len(fam)} circles meet it in >= 6 points',
          flush=True)

    def circle_vec(h, eps, pts, sg):
        at = DL.coords_at(h)
        v = np.zeros(99, dtype=np.int64)
        split = set(rng.choice(8, 2, replace=False).tolist())
        for j, (p, s) in enumerate(zip(pts, sg)):
            c1, c2 = at[p]
            if j in split:
                v[c1], v[c2] = eps[c1] * 4 * s, eps[c2] * 4 * s
            else:
                c = (c1, c2)[rng.integers(2)]
                v[c] = eps[c] * s
        return v

    def pair_vec(h, eps):
        at = DL.coords_at(h)
        v = np.zeros(99, dtype=np.int64)
        D = rng.choice(sorted(target), 3, replace=False)
        d = rng.permutation([1, 2, 3]) * rng.choice([1, -1], 3)
        for p, t in zip(D, d):
            c1, c2 = at[int(p)]
            v[c1], v[c2] = eps[c1] * t, -eps[c2] * t
        return v

    def line_vecs(V, h, eps):
        while True:
            (l1, d1), (l2, d2) = [lines_c[i] for i in rng.choice(8, 2, replace=False)]
            if Hb.chi(d1) != Hb.chi(d2):
                break
        c = -Hb.chi(d1) * Hb.chi(d2)
        at = DL.coords_at(h)
        sig = {}
        for y in l1:
            sig[y] = sig.get(y, 0) + 1
        for y in l2:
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
        bits = (np.arange(2 ** len(alt0))[:, None] >> np.arange(len(alt0))[None, :]) & 1
        X = base[None, :] + bits @ np.stack(alt1) + (1 - bits) @ np.stack(alt0)
        return list(X[~np.any((X @ V) % 7, axis=1)])

    def try_up(V, h, eps, v):
        if not np.any(v % 7) or np.any(V.T @ v % 7) or DL.in_colspace(V, v):
            return None
        return DL.apply_step(V, v, h, eps, V0)

    V, (h, eps) = V0.copy(), DL.start_homes()
    U = set()
    st = {'up': 0, 'down': 0, 'H fail': 0, 'S fail': 0, 'below fail': 0}
    minout = 99
    t0 = time.time()
    for step in range(nsteps):
        rank = M.rank7(V)
        res, kind, x = None, None, None
        if rank > 18 and (rank >= 34 or rng.random() < pdown):
            r4 = DL.isd_down(V, h, eps, rng, V0, 4)
            if r4 is not None:
                res, x, kind = r4[:3], r4[3], 'down'
        if res is None:
            for _ in range(4000):
                u = rng.random()
                if u < 0.55:
                    pts, sg = concw[rng.integers(len(concw))] if rng.random() < 0.6 else famw[rng.integers(len(famw))]
                    v, kd = circle_vec(h, eps, pts, sg), 'circ'
                    r = try_up(V, h, eps, v)
                elif u < 0.8:
                    r, v, kd = None, None, 'line2'
                    for y in line_vecs(V, h, eps):
                        r = DL.apply_step(V, y, h, eps, V0)
                        if r is not None:
                            v = y
                            break
                else:
                    v, kd = pair_vec(h, eps), 'p222'
                    r = try_up(V, h, eps, v)
                if r is not None:
                    res, x, kind = r, v, kd
                    break
        if res is None:
            print('stopped: no step found', flush=True)
            break
        up = M.rank7(res[0]) == rank + 1
        if kind == 'line2' and not up:
            kind = 'd-line2'
        V, h, eps = res
        U |= {i for i in range(99) if x[i] % 7}
        st['up' if up else 'down'] += 1
        okH = DL.check_H(V, h, eps, H, h0)
        okS = shadow(V, gmat(Qz, h, eps), K0) is not None
        below = DL.kernel_inside(M.nullspace7(V), K0)
        st['H fail'] += not okH
        st['S fail'] += not okS
        st['below fail'] += not below
        Bm = DL.colbasis((V @ K0) % 7)
        rB = Bm.shape[0]
        words = DL.isd_short(DL.colbasis(V % 7), 30, 6, rng, p=2)
        outs = [w for w in words if rk(np.vstack([Bm, w]) if rB else w[None, :]) > rB]
        mo = min((int(np.count_nonzero(w)) for w in outs), default=99)
        minout = min(minout, mo)
        at = DL.coords_at(h)
        both = sum(1 for p in target if all(i in U for i in at[p]))
        print(f'{step + 1:4d} {kind:7s} 7-rank {M.rank7(V)}  (H) {okH}  (S) {okS}  below {below}  |U| {len(U)}  '
              f'target points with both coordinates touched {both}/{len(target)}  lightest word outside B found: '
              f'{"none of weight <= 30" if mo == 99 else mo}  ({time.time() - t0:.0f}s)', flush=True)
    print(f"seed {seed}: {st['up']} up, {st['down']} down; (H) failed {st['H fail']}, (S) failed {st['S fail']}, the "
          f"start below failed {st['below fail']} times; lightest word outside B found over the walk: "
          f"{'none of weight <= 30' if minout == 99 else minout}", flush=True)
    sys.exit(0 if st['H fail'] == st['S fail'] == st['below fail'] == 0 else 1)


def main():
    if len(sys.argv) > 1 and sys.argv[1] == 'walk':
        walk_main(int(sys.argv[2]), int(sys.argv[3]))
    if len(sys.argv) > 1 and sys.argv[1] == 'break':
        break_main(int(sys.argv[2]), int(sys.argv[3]))
    fast = '--fast' in sys.argv
    t0 = time.time()
    rng = np.random.default_rng(20261210)
    C, V0, Qz, H, h0 = DL.setup_all()
    parts_abde(V0, Qz, H, h0, rng, fast)
    part_c(V0, Qz, H, h0, rng, fast)
    from descent_calibration import FAILS
    print(('ALL CHECKS PASS' if not FAILS else f'{len(FAILS)} CHECKS FAILED') + f'  ({time.time() - t0:.0f}s)')
    sys.exit(1 if FAILS else 0)


if __name__ == '__main__':
    main()
