"""D9: the distance from the start (DESCENT.md Part 8).

For simplices V and R with frames L and L_R, d(V, R) = log_7 [L : L cap L_R].  In the frame of V the vectors of the
frame of R are the columns of V V_R^{-1} = S/49, where S = (100 V V_R^T - (V 1)(V_R 1)^T)/100 is an integer matrix
(V_R^T V_R = 49 (I + J), and the two frames agree away from 7).  So 7^d(V, R) is the order of the span of the columns
of S in (Z/49)^99.

(a) Lemma 36.1 on pairs of simplices of mixed walks: d is symmetric, r(V) - r(R) <= d(V, R) <= the number of steps
    between them, and equality d(V, R) = r(V) - r(R) implies that R lies below V.  Theorem 37.1 with earlier simplices
    R of the walk as references: whenever R lies below every simplex of the walk from R to V, equality holds.  Both
    answers occur.
(b) Theorem 37.1 at every simplex of the mixed walks, by exact lattice arithmetic that does not use the formula
    above: [L : L cap L0] = 7^(r - 16) (Hermite normal form of L + L0), and L0 = (L0 cap M) + (L0 cap L) (a rank
    test mod 7).
(c) Corollary 37.2(a), from the formula: 2 V V0^T = (V 1)(V0 1)^T (mod 7), and S/7 has 7-rank r - 16.
(d) Corollary 37.2(b): B = V ker(V0 mod 7) is the image of 7 L0 in L/7L, and its annihilator is the image F of
    L cap L0, of dimension 115 - r.  Random words c of C_V lie in B exactly when they are orthogonal to F (both
    answers occur).  At every down-step the word lies in B and is orthogonal to F.
(e) Corollary 37.2(c): (S) holds exactly when Qbar sigma_h(z) = Qbar sigma_h0(z) (mod 7) for every z in L cap L0,
    with sigma_h in the frame of V and sigma_h0 in the start's.  Control: with the homes of two coordinates swapped,
    the two tests still agree.
(f) Proposition 37.4: I, the image of 7L in L0/7L0 (the columns of S^T/7, in the start's frame), is totally isotropic,
    lies in C_V0-perp, has dimension r - 16, meets C_V0 only in 0, and vanishes off the coordinates the walk touched.
    At every step the step vector lies in L0; a down-step word lies in I and I shrinks to a hyperplane; an up-step
    word does not, and I grows by it.

Usage: python3 -I descent_distance.py          (about 5 minutes; prints the report)
       python3 -I descent_distance.py --fast   (about 25 seconds: one shorter walk)
       python3 -I descent_distance.py walk SEED NSTEPS   (the mixed walk of descent_shadow.py walk SEED NSTEPS, a line
                                                          per simplex; DESCENT.md §38 uses seeds 6-8 with 200 steps)
"""
import os
import sys
import time

import flint
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import descent_depth2 as M  # noqa: E402
import descent_long as DL  # noqa: E402
import descent_shadow as DS  # noqa: E402
from descent_calibration import check  # noqa: E402

ONE = np.ones(99, dtype=np.int64)
rk = DS.rk


# ---------------------------------------------------------------- the distance, from the formula
def frame_matrix(V, VR):
    """S = 49 V VR^{-1}: its columns are 49 times the vectors of the frame of VR, in the frame of V"""
    D = 100 * (V @ VR.T) - np.outer(V @ ONE, VR @ ONE)
    assert not np.any(D % 100), 'the frames differ away from 7'
    return D // 100


def dist(V, VR):
    """d(V, R).  With n0 and n1 the numbers of Smith invariants of S of 7-valuation 0 and 1, the span of the columns
    of S in (Z/49)^99 has order 7^(2 n0 + n1).  n0 is the 7-rank of S, and n0 + n1 the dimension of the span of
    the columns of S and of S k / 7 for k in ker(S mod 7)"""
    S = frame_matrix(V, VR)
    S7 = S % 7
    n0 = rk(S7)
    if n0 == 99:
        return 198
    K = M.nullspace7(S7)
    T = S @ K
    assert not np.any(T % 7)
    return n0 + rk(np.hstack([S7, (T // 7) % 7]))


def below(VR, Kv):
    """R lies below V: ker(V mod 7) inside ker(VR mod 7), with Kv a basis of ker(V mod 7) as columns"""
    return Kv.size == 0 or not np.any((VR @ Kv) % 7)


# ---------------------------------------------------------------- the distance from the start, by lattices
class StartLattice:
    """exact arithmetic with the start's frame L0 (coordinates of L0) and L"""

    def __init__(self, V0, K0):
        self.V0inv = flint.fmpq_mat(V0.tolist()).inv()
        # L0 cap M = {V0 y / 7 : V0 y = 0 (mod 7)}: its image in L0/7L0 is spanned by V0 K0 / 7 and V0
        W = V0 @ K0
        assert not np.any(W % 7)
        self.M0 = np.hstack([(W // 7) % 7, V0 % 7])

    def data(self, V):
        """(d, star, k): [L : L cap L0] = 7^d from the Hermite normal form of 7^k (L + L0) in the coordinates of
        L0, where 7^k is the least power with 7^k L inside L0; star says L0 = (L0 cap M) + (L0 cap L)"""
        G = flint.fmpq_mat(V.tolist()) * self.V0inv      # columns: the frame of V0 in the frame of V
        den = 1
        for i in range(99):
            for j in range(99):
                q = int(G[i, j].q)
                den = den * q // np.gcd(den, q)
        k, t = 0, den
        while t % 7 == 0:
            t //= 7
            k += 1
        assert t == 1, 'denominator prime to 7'
        P = 7 ** k
        # G is orthogonal (both frames are orthonormal), so the rows of P G are P times the frame of V in the
        # coordinates of L0
        S = [[int(G[i, j] * P) for j in range(99)] for i in range(99)]
        H = flint.fmpz_mat(S + [[P if i == j else 0 for j in range(99)] for i in range(99)]).hnf()
        Hm = flint.fmpz_mat([[int(H[i, j]) for j in range(99)] for i in range(99)])
        logdet = 0
        for i in range(99):
            x = int(Hm[i, i])
            while x % 7 == 0:
                x //= 7
                logdet += 1
        d = 99 * k - logdet
        # L cap L0 = dual of L + L0: its basis (rows, coordinates of L0) is P H^{-T}
        D = flint.fmpq_mat(Hm.tolist()).inv().transpose() * P
        Dm = np.array([[int(D[i, j]) for j in range(99)] for i in range(99)], dtype=object)
        assert all(D[i, j].q == 1 for i in range(99) for j in range(99))
        star = rk(np.hstack([self.M0, np.array(Dm.T % 7, dtype=np.int64)])) == 99
        return d, star, k


# ---------------------------------------------------------------- Corollary 37.2 at one simplex
def corollary_data(V, h, eps, V0, K0, Qz, h0e):
    """returns a dict: congruence 2 V V0^T = (V 1)(V0 1)^T, rank of S/7, B = image of 7 L0, dim F, the basis F of
    the image of L cap L0 (columns), and the test (A) of Corollary 37.2(c)"""
    S = frame_matrix(V, V0)
    out = {'cong': not np.any((2 * (V @ V0.T) - np.outer(V @ ONE, V0 @ ONE)) % 7), 'k1': not np.any(S % 7)}
    if not out['k1']:
        return out
    T = S.T // 7                          # L0-coordinates of x in L: T x / 7
    out['rankT'] = rk(T % 7)
    Bm = (V @ K0) % 7
    I7 = (S // 7) % 7                     # image of 7 L0 in L/7L
    out['B_is_7L0'] = rk(Bm) == rk(I7) == rk(np.hstack([Bm, I7]))
    F = M.nullspace7(T % 7)               # image of L cap L0 in L/7L
    out['F'] = F
    out['dimF'] = F.shape[1]
    out['FperpB'] = not np.any((F.T @ Bm) % 7)
    out['A'] = test_A(F, T, h, eps, h0e, Qz)
    # Proposition 37.4: I = image of 7L in L0/7L0 (the start's frame) is spanned by the columns of T
    I0 = T % 7
    out['T'], out['I'] = T, I0
    out['I_ok'] = (not np.any((I0.T @ I0) % 7) and not np.any((V0.T @ I0) % 7)
                   and rk(np.hstack([V0 % 7, I0])) == 16 + out['rankT'])
    out['suppI'] = int(np.count_nonzero(np.any(I0, axis=1)))
    return out


def step_in_start_frame(cprev, c, vc, up):
    """Proposition 37.4 at a step from V (data cprev) to V' (data c): the step vector lies in L0; a down-step word
    lies in I and I' is a hyperplane of I; an up-step word does not, and I' = I + F_7 v"""
    x = cprev['T'] @ vc
    if np.any(x % 7):
        return False
    v0 = (x // 7) % 7
    Ip, In = cprev['I'], c['I']
    rp, rn = rk(Ip), rk(In)
    if up:
        return (not DS.in_span(Ip, v0)) and rn == rp + 1 and rk(np.column_stack([Ip, v0, In])) == rn
    return DS.in_span(Ip, v0) and rn == rp - 1 and rk(np.hstack([Ip, In])) == rp


def test_A(F, T, h, eps, h0e, Qz):
    """Qbar sigma_h(z) = Qbar sigma_h0(z0) for the lifts z of a basis of F, z0 = T z / 7 the start's coordinates"""
    Z0 = T @ F
    assert not np.any(Z0 % 7)
    Z0 //= 7
    diff = DL.home_matrix(h, eps) @ F - DL.home_matrix(*h0e) @ Z0
    return not np.any((Qz @ diff) % 7)


# ---------------------------------------------------------------- the checks
def walk_checks(V0, Qz, H, rng, rng_ctrl, nsteps, st, SL, K0, h0e, pairs=True):
    Vs, Ks, ranks = [V0], [K0], [16]
    cprev, U = corollary_data(V0, *h0e, V0, K0, Qz, h0e), set()
    for V, h, eps, res, up, kind in DS.mixed_steps(V0, H, rng, nsteps):
        V1, h1, e1, vc, lam = res
        st['simp'] += 1
        r = rk(V1)
        # (d) at the down-step, at V before the step
        if not up:
            st['down'] += 1
            Bm = (V @ K0) % 7
            st['down_inB'] += DS.in_span(Bm, vc)
            st['down_perpF'] += 'F' in cprev and not np.any((cprev['F'].T @ vc) % 7)
        # (b) lattices
        d, star, k = SL.data(V1)
        st['b_d'] += d == r - 16
        st['b_star'] += star
        st['b_k1'] += k == 1
        # (c), (d), (e)
        c = corollary_data(V1, h1, e1, V0, K0, Qz, h0e)
        st['c_cong'] += c['cong'] and c['k1']
        st['c_rank'] += c.get('rankT') == r - 16
        st['c_agree'] += c.get('rankT') == d
        st['d_B'] += bool(c.get('B_is_7L0')) and rk((V1 @ K0) % 7) == r - 16
        st['d_dimF'] += c.get('dimF') == 115 - r and bool(c.get('FperpB'))
        if 'F' in c:
            F, Bm = c['F'], (V1 @ K0) % 7
            for t in range(4):
                y = rng_ctrl.integers(0, 7, 99) if t < 3 else K0 @ rng_ctrl.integers(0, 7, K0.shape[1])
                w = (V1 @ y) % 7
                inB, perp = DS.in_span(Bm, w), not np.any((F.T @ w) % 7)
                st['d_words'] += 1
                st['d_agree'] += inB == perp
                st['d_inB'] += inB
            G1 = DS.gmat(Qz, h1, e1)
            okS = DS.shadow(V1, G1, K0) is not None
            st['e_S'] += okS
            st['e_agree'] += okS == c['A']
            h2 = DS.swap_homes(h1, range(1, 99), rng_ctrl)
            T = frame_matrix(V1, V0).T // 7
            okS2 = DS.shadow(V1, DS.gmat(Qz, h2, e1), K0) is not None
            okA2 = test_A(F, T, h2, e1, h0e, Qz)
            st['e_ctrl'] += okS2 == okA2
            st['e_ctrl_fail'] += not okS2
            # (f) Proposition 37.4
            U |= {int(i) for i in np.nonzero(vc % 7)[0]}
            off = [i for i in range(99) if i not in U]
            st['f_I'] += c['I_ok'] and not np.any(c['I'][off])
            st['f_step'] += 'I' in cprev and step_in_start_frame(cprev, c, vc, up)
            st['f_supp_max'] = max(st['f_supp_max'], c['suppI'])
        cprev = c
        Vs.append(V1)
        Ks.append(M.nullspace7(V1))
        ranks.append(r)
    if not pairs:
        return
    n = len(Vs)
    for j in range(n):
        for i in range(j):
            dij = dist(Vs[j], Vs[i])
            st['pairs'] += 1
            st['a_bounds'] += abs(ranks[j] - ranks[i]) <= dij <= j - i
            if (i + j) % 7 == 0:
                st['a_sym_n'] += 1
                st['a_sym'] += dist(Vs[i], Vs[j]) == dij
            eq = dij == ranks[j] - ranks[i]
            bel = below(Vs[i], Ks[j])
            along = all(below(Vs[i], Ks[m]) for m in range(i, j + 1))
            st['a_eq'] += eq
            st['a_eq_below'] += (not eq) or bel
            st['a_along'] += along
            st['a_along_eq'] += (not along) or eq
            st['a_below_not_along'] += bel and not along
            st['a_bna_eq'] += bel and not along and eq
            if i == 0:
                st['a_start'] += dij == ranks[j] - 16


def main_checks(fast):
    t0 = time.time()
    C, V0, Qz, H, h0 = DL.setup_all()
    K0 = M.nullspace7(V0)
    h0e = DL.start_homes()
    SL = StartLattice(V0, K0)
    keys = ['simp', 'down', 'down_inB', 'down_perpF', 'b_d', 'b_star', 'b_k1', 'c_cong', 'c_rank', 'c_agree', 'd_B',
            'd_dimF', 'd_words', 'd_agree', 'd_inB', 'e_S', 'e_agree', 'e_ctrl', 'e_ctrl_fail', 'pairs', 'a_bounds',
            'a_sym_n', 'a_sym', 'a_eq', 'a_eq_below', 'a_along', 'a_along_eq', 'a_below_not_along', 'a_bna_eq',
            'a_start', 'f_I', 'f_step', 'f_supp_max']
    st = dict.fromkeys(keys, 0)
    walks, length = (1, 20) if fast else (3, 60)
    print('D9. The distance from the start (Lemma 36.1, Theorem 37.1, Corollary 37.2), along mixed walks')
    for w in range(walks):
        walk_checks(V0, Qz, H, np.random.default_rng(900 + w), np.random.default_rng(950 + w), length, st, SL, K0,
                    h0e)
    n, p = st['simp'], st['pairs']
    print(f'  {walks} mixed walks of {length} steps: {n} simplices, {st["down"]} down-steps, {p} pairs of simplices '
          f'({time.time() - t0:.0f}s)')
    check('D9(a) Lemma 36.1: |r(V) - r(R)| <= d(V, R) <= number of steps, on all pairs', st['a_bounds'] == p,
          f'{p} pairs; d symmetric at {st["a_sym"]} of {st["a_sym_n"]} tested')
    check('D9(a) Lemma 36.1(c): d(V, R) = r(V) - r(R) implies R below V', st['a_eq_below'] == p,
          f'equality at {st["a_eq"]} of {p} pairs')
    check('D9(a) Theorem 37.1 with reference R: R below all along the walk from R to V implies d(V, R) = r(V) - r(R)',
          st['a_along_eq'] == p and 0 < st['a_along'] < p,
          f'{st["a_along"]} such pairs; equality fails at {p - st["a_eq"]} pairs; R below V but not all along: '
          f'{st["a_below_not_along"]} pairs, equality at {st["a_bna_eq"]} of them')
    check('D9(b) Theorem 37.1 by lattices: [L : L cap L0] = 7^(r - 16) and L0 = (L0 cap M) + (L0 cap L)',
          st['b_d'] == st['b_star'] == n and st['a_start'] == n, f'{n} simplices; 7 L0 inside L at {st["b_k1"]}')
    check('D9(c) Corollary 37.2(a): 2 V V0^T = (V 1)(V0 1)^T (mod 7), S/7 of 7-rank r - 16 (= the d of (b))',
          st['c_cong'] == st['c_rank'] == st['c_agree'] == n, f'{n} simplices')
    check('D9(d) Corollary 37.2(b): B = image of 7 L0 (dimension r - 16), F = image of L cap L0 = B-perp (dimension '
          '115 - r)', st['d_B'] == st['d_dimF'] == n, f'{n} simplices')
    check('D9(d) a word of C_V lies in B exactly when it is orthogonal to F', st['d_agree'] == st['d_words'] and
          0 < st['d_inB'] < st['d_words'], f'{st["d_words"]} words, {st["d_inB"]} in B')
    check('D9(d) every down-step word lies in B and is orthogonal to L cap L0',
          st['down_inB'] == st['down_perpF'] == st['down'] > 0, f'{st["down"]} down-steps')
    check('D9(e) Corollary 37.2(c): (S) exactly when Qbar sigma_h = Qbar sigma_h0 on L cap L0',
          st['e_agree'] == n == st['e_S'], f'(S) at {st["e_S"]} of {n}')
    check('D9(e) control: two homes swapped, the two tests agree', st['e_ctrl'] == n and st['e_ctrl_fail'] > 0,
          f'(S) fails at {st["e_ctrl_fail"]} of {n}, and the congruence with it')
    check('D9(f) Proposition 37.4: I = image of 7L in L0/7L0 is totally isotropic, in C_V0-perp, meets C_V0 in 0, '
          'and vanishes off the touched coordinates', st['f_I'] == n,
          f'{n} simplices; |supp I| up to {st["f_supp_max"]}')
    check('D9(f) every step vector lies in L0; a down-step word lies in I (I\' a hyperplane of I), an up-step word '
          'does not (I\' = I + F_7 v)', st['f_step'] == n, f'{n} steps')
    from descent_calibration import FAILS
    print(('ALL CHECKS PASS' if not FAILS else f'{len(FAILS)} CHECKS FAILED') + f'  ({time.time() - t0:.0f}s)')
    sys.exit(1 if FAILS else 0)


def walk_main(seed, nsteps):
    C, V0, Qz, H, h0 = DL.setup_all()
    K0 = M.nullspace7(V0)
    h0e = DL.start_homes()
    SL = StartLattice(V0, K0)
    rng = np.random.default_rng(seed)
    t0 = time.time()
    cnt = dict.fromkeys(['n', 'up', 'down', 'd', 'star', 'k1', 'cong', 'S', 'A', 'I'], 0)
    cprev, supp = corollary_data(V0, *h0e, V0, K0, Qz, h0e), []
    print(f'=== descent_distance.py walk {seed} {nsteps}')
    for V, h, eps, res, up, kind in DS.mixed_steps(V0, H, rng, nsteps):
        V1, h1, e1, vc, lam = res
        r = rk(V1)
        d, star, k = SL.data(V1)
        c = corollary_data(V1, h1, e1, V0, K0, Qz, h0e)
        okS = DS.shadow(V1, DS.gmat(Qz, h1, e1), K0) is not None
        okI = 'I' in c and c['I_ok'] and step_in_start_frame(cprev, c, vc, up)
        cnt['I'] += okI
        supp.append(c.get('suppI', 99))
        cprev = c
        cnt['n'] += 1
        cnt['up' if up else 'down'] += 1
        cnt['d'] += d == r - 16
        cnt['star'] += star
        cnt['k1'] += k == 1
        cnt['cong'] += c['cong'] and c.get('rankT') == d
        cnt['S'] += okS
        cnt['A'] += c.get('A') == okS
        label = kind if up or kind == 'down' else 'd-' + kind
        print(f"{cnt['n']:4d} {label:7s} 7-rank {r}  d(V, V0) {d}  (r - 16 = {r - 16})  7L0 in L {k == 1}  "
              f"L0 = (L0 cap M) + (L0 cap L) {star}  congruence {c['cong']}  (S) {okS} = (A) {c.get('A')}  "
              f"Prop 37.4 {okI}  |supp I| {c.get('suppI')}  ({time.time() - t0:.0f}s)", flush=True)
    tot = cnt['n']
    print(f"seed {seed}: {tot} steps, {cnt['up']} up, {cnt['down']} down; d(V, V0) = r - 16 at {cnt['d']}, "
          f"L0 = (L0 cap M) + (L0 cap L) at {cnt['star']}, 7 L0 inside L at {cnt['k1']}, the congruence with rank "
          f"r - 16 at {cnt['cong']}, (S) at {cnt['S']}, (S) = (A) at {cnt['A']}, Proposition 37.4 at {cnt['I']} of "
          f"{tot} simplices; |supp I| <= 35 at {sum(x <= 35 for x in supp)}, largest {max(supp, default=0)}")
    ok = all(cnt[key] == tot for key in ('d', 'star', 'k1', 'cong', 'S', 'A', 'I'))
    sys.exit(0 if ok else 1)


def main():
    if len(sys.argv) > 1 and sys.argv[1] == 'walk':
        walk_main(int(sys.argv[2]), int(sys.argv[3]))
    main_checks('--fast' in sys.argv)


if __name__ == '__main__':
    main()
