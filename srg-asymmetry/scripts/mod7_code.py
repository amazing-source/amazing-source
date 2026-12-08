"""MOD7_CODE.md: exact checks for the uniform mod-7 theory of the family srg(2m^2+1, 2m, 1, 2).

Every check can fail. Each line ends in PASS or FAIL. Negative controls are checks that a 7-specific identity
does NOT hold when 7 does not divide m; they PASS when the identity fails. The script exits 1 on any FAIL.

  A. Arithmetic of the family (all six m with d | 63): multiplicities; m = 7 (mod 49) and v = 99 (mod 686)
     exactly when 7 | m; S^2 = d^2 I + c J with c = v - 4k + 2 lambda + 2 mu; which theorems of
     Greaves-Iverson-Jasper-Mixon (arXiv:2012.13642, Thms 4.4 and 4.6) apply at which primes.
  B. Spectral dilation: member(d) = ((t-1)/2) I + t Y with Y carrying the eigenvalues of member(d/t).
  C. Graph-free local structure modulo 7 (forced by lambda = 1, mu = 2), for m = 7, 56, 497, with negative
     controls m = 2, 11: T^-1 = 5I + 4P + 3J; det T and the type of the local space; the relation
     4 y_v + sum y_x = 0; projection norm 2 and residual norm 5; the five product classes with their counts;
     isotropy of distinguished codewords and the congruence |B n B'| = 2 + 3a of the fractional theorem;
     the bounds 2m <= g7 <= g.
  D. Real graphs: Paley(9) and BvLS(243) (negative controls at 7, positive controls at 3, bordered);
     descendants; the twisted geometry G_147 (local identities hold, the relation fails exactly at distance 3);
     the Petersen graph at 3 (Smith form 1^g p^(n-2g) p^(2g), self-dual Z/9 code, Jordan data);
     random 14-regular graphs on 99 vertices (the criterion fails, as it must).

Usage: python3 -I mod7_code.py            (about 15 seconds; writes nothing, prints the report)
"""
import itertools
import random
import sys
from collections import Counter, deque
from fractions import Fraction

import numpy as np

FAILS = []


def check(label, ok, detail=''):
    print(f'  [{"PASS" if ok else "FAIL"}] {label}' + (f'  ({detail})' if detail else ''))
    if not ok:
        FAILS.append(label)


def isqrt_exact(n):
    r = int(round(n ** 0.5))
    while r * r > n:
        r -= 1
    while (r + 1) ** 2 <= n:
        r += 1
    return r if r * r == n else None


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def rank_det_mod(M, p):
    """Rank and (for square full-rank input) determinant modulo the prime p, by vectorised elimination."""
    A = np.array(M, dtype=np.int64) % p
    n, ncols = A.shape
    r, det = 0, 1
    for c in range(ncols):
        if r == n:
            break
        piv = np.nonzero(A[r:, c])[0]
        if piv.size == 0:
            det = 0
            continue
        i = r + int(piv[0])
        if i != r:
            A[[r, i]] = A[[i, r]]
            det = -det
        det = det * int(A[r, c]) % p
        A[r] = A[r] * pow(int(A[r, c]), p - 2, p) % p
        col = A[:, c].copy()
        col[r] = 0
        nz = np.nonzero(col)[0]
        if nz.size:
            A[nz] = (A[nz] - np.outer(col[nz], A[r])) % p
        r += 1
    if r < min(n, ncols):
        det = 0
    return r, det % p


def matmul_mod(X, Y, p):
    """Exact product modulo p of small-entry integer matrices, through float64 BLAS (entries stay < 2^53)."""
    Z = np.asarray(X, dtype=np.float64) @ np.asarray(Y, dtype=np.float64)
    return np.rint(Z).astype(np.int64) % p


# ---------------------------------------------------------------------------------------------------------
# A. Arithmetic
# ---------------------------------------------------------------------------------------------------------

MS = [1, 2, 7, 11, 56, 497]
OPEN = [7, 56, 497]


def params(m):
    v, k, lam, mu = 2 * m * m + 1, 2 * m, 1, 2
    d = isqrt_exact(8 * m - 7)
    r, s = (d - 1) // 2, -(d + 1) // 2
    num = 2 * k + (v - 1) * (lam - mu)          # f, g = ((v-1) -+ num/d)/2
    f2 = (v - 1) - Fraction(num, d)
    g2 = (v - 1) + Fraction(num, d)
    return dict(m=m, v=v, k=k, lam=lam, mu=mu, d=d, r=r, s=s, f=f2 / 2, g=g2 / 2)


def part_A():
    print('\nA. Arithmetic of the family')
    print('   m       v     k   d    r     s        f        g    v mod 686   c = v-4k+2l+2mu')
    for m in MS:
        P = params(m)
        v, k, d = P['v'], P['k'], P['d']
        c = v - 4 * k + 2 * P['lam'] + 2 * P['mu']
        print(f'   {m:<4}{v:>8}{k:>6}{d:>4}{P["r"]:>5}{P["s"]:>6}{str(P["f"]):>9}{str(P["g"]):>9}{v % 686:>12}   {c}')
    ok = all(params(m)['f'].denominator == 1 and params(m)['g'].denominator == 1 for m in MS)
    check('multiplicities integral for all six m (d | 63)', ok)
    # 7 | m  <=>  7 | d ; then m = 7 (mod 49), v = 99 (mod 686), v = 1 (mod 49)
    rows = []
    for m in MS:
        P = params(m)
        seven = (m % 7 == 0)
        rows.append((m, seven, P['d'] % 7 == 0, m % 49 == 7, P['v'] % 686 == 99, P['v'] % 49 == 1))
    check('7 | m exactly when 7 | d', all(a == b for _, a, b, *_ in rows))
    check('m = 7 (mod 49) and v = 99 (mod 686) exactly when 7 | m',
          all((a == c) and (a == e) for _, a, _, c, e, _ in rows),
          ', '.join(f'm={m}: v mod 686 = {params(m)["v"] % 686}' for m in MS))
    check('v = 1 (mod 49) whenever 7 | m', all(f for _, a, _, _, _, f in rows if a))
    # (e, n) and S^2 = d^2 I + c J, with 49 | d^2 and 49 | c for the open members
    for m in OPEN:
        P = params(m)
        e, n = P['d'] // 7, m // 7
        c = 2 * m * m - 8 * m + 7
        check(f'm={m}: (e, n) = ({e}, {n}); S^2 = {P["d"] ** 2} I + {c} J = 49({e * e} I + {c // 49} J)',
              P['d'] == 7 * e and m == 7 * n and c % 49 == 0 and c == P['v'] - 4 * m * 2 + 6)
        # U = S^2/49 is invertible over Z_7: eigenvalue e^2 on j-perp and ((2m^2-4m)/7)^2 on j
        uj = ((2 * m * m - 4 * m) // 7) ** 2
        check(f'm={m}: S^2/49 invertible over Z_7 (eigenvalues e^2 = {e * e % 7} on j-perp and {uj % 7} on j, mod 7)',
              e * e % 7 != 0 and uj % 7 != 0 and (2 * m * m - 4 * m) % 7 == 0)
    # GIJM hypotheses (arXiv:2012.13642): Thm 4.6 needs p | v-4k+2l+2mu; Thm 4.4 needs p | k-2mu and
    # p | v-3k+2l+1. At a special prime (p | d) the ETF parameters (2r+1, 1, 2r-2s) are (0, 1, 0).
    print('   GIJM theorems by prime (n = number of frame vectors; (a,b,c) mod p; dimension statement)')
    for m in MS:
        P = params(m)
        v, k, lam, mu, r, s = P['v'], P['k'], P['lam'], P['mu'], P['r'], P['s']
        for p in (3, 5, 7):
            t46 = (v - 4 * k + 2 * lam + 2 * mu) % p == 0
            t44 = (k - 2 * mu) % p == 0 and (v - 3 * k + 2 * lam + 1) % p == 0
            if not (t46 or t44) or m == 1:
                continue
            a, cc = (2 * r + 1) % p, (2 * r - 2 * s) % p
            special = (r - s) % p == 0
            if t46:
                mp = 0
                while v % p ** (mp + 1) == 0:
                    mp += 1
                if special:
                    dim = f'd <= min(f+1,g+1) = {min(P["f"], P["g"]) + 1}'
                    if (v - 2 * k + 2 * r) % p ** (mp + 1) == 0:
                        dim = f'd <= g = {P["g"]}'
                else:
                    dim = f'd = g+1 = {P["g"] + 1}' if (v - 2 * k + 2 * r) % p else f'd = g = {P["g"]}'
                print(f'     m={m:<4} p={p}  Thm 4.6: n = v = {v}, (a,b,c) = ({a},1,{cc}), {dim}'
                      + ('   [special prime]' if special else ''))
            if t44:
                dim = f'd <= min(f+1,g+1) = {min(P["f"], P["g"]) + 1}' if special else f'd = g+1 = {P["g"] + 1}'
                print(f'     m={m:<4} p={p}  Thm 4.4: n = v+1 = {v + 1}, (a,b,c) = ({a},1,{cc}), {dim}'
                      + ('   [special prime]' if special else ''))
    # the published example: (99,14,1,2) at p = 5 gives a (2,1,4)-ETF of 100 vectors in dimension 45
    P = params(7)
    check('reproduces GIJM Example 5.5: 99-graph at p = 5 gives a (2,1,4)-ETF, n = 100, d = 45',
          (P['k'] - 4) % 5 == 0 and (P['v'] - 3 * P['k'] + 3) % 5 == 0 and (2 * P['r'] + 1) % 5 == 2
          and (2 * P['r'] - 2 * P['s']) % 5 == 4 and P['g'] + 1 == 45)
    # special primes: unbordered square-zero at 7 (7 does not divide v), bordered at 3 (3 | v)
    for m in MS:
        P = params(m)
        v, k, d = P['v'], P['k'], P['d']
        c = 2 * m * m - 8 * m + 7
        s7 = (d * d) % 7 == 0 and c % 7 == 0                       # S^2 = 0 mod 7
        # bordered B = [[0, 1^T], [1, S]]: B^2 = [[v, (v-1-2k) 1^T], [., J + d^2 I + c J]]
        b3 = v % 3 == 0 and (v - 1 - 2 * k) % 3 == 0 and (d * d) % 3 == 0 and (1 + c) % 3 == 0
        print(f'     m={m:<4} S^2 = 0 mod 7: {s7!s:<5}  bordered B^2 = 0 mod 3: {b3}')
    check('S^2 = 0 (mod 7) exactly for m = 7, 56, 497',
          [m for m in MS if (params(m)['d'] ** 2) % 7 == 0 and (2 * m * m - 8 * m + 7) % 7 == 0] == OPEN)
    check('bordered B^2 = 0 (mod 3) exactly for m = 2, 11, 56, 497',
          [m for m in MS if params(m)['v'] % 3 == 0 and (params(m)['v'] - 1 - 4 * m) % 3 == 0
           and params(m)['d'] % 3 == 0 and (2 * m * m - 8 * m + 8) % 3 == 0] == [2, 11, 56, 497])
    check('bordered B^2 != 0 (mod 7) for the open members (v = 1 mod 7: the border does not vanish)',
          all(params(m)['v'] % 7 == 1 for m in OPEN))


# ---------------------------------------------------------------------------------------------------------
# B. Spectral dilation
# ---------------------------------------------------------------------------------------------------------

def part_B():
    print('\nB. Spectral dilation: member(d) = ((t-1)/2) I + t Y, Y with the eigenvalues of member(d/t)')
    by_d = {params(m)['d']: m for m in MS}
    ok_all = True
    for d in sorted(by_d):
        for dp in sorted(by_d):
            if d % dp or d == dp:
                continue
            t = d // dp
            m, mp = by_d[d], by_d[dp]
            P, Q = params(m), params(mp)
            c0 = Fraction(t - 1, 2)
            ok = (c0 + t * Q['r'] == P['r'] and c0 + t * Q['s'] == P['s']
                  and Fraction(2 * m - 2 - c0 * c0 - c0, t * t) == 2 * mp - 2)
            ok_all &= ok
            print(f'     v={P["v"]:<7} = dilation by t={t:<3} (centre {c0}) of v={Q["v"]:<5}:'
                  f'  Y^2 + Y - {2 * mp - 2} I = (2/{t * t}) J   {"ok" if ok else "WRONG"}')
    check('all 14 dilation identities (pairs d\' | d among divisors of 63)', ok_all)


# ---------------------------------------------------------------------------------------------------------
# C. Graph-free local structure modulo 7
# ---------------------------------------------------------------------------------------------------------

def local_model(m):
    """N(v) = 2m points 0..2m-1, line-mates i <-> i^1. T = Seidel Gram of N(v). Labels of distance-2 vertices
    are pairs {a,b} of points on different lines."""
    n = 2 * m
    P = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        P[i, i ^ 1] = 1
    J, I = np.ones((n, n), dtype=np.int64), np.eye(n, dtype=np.int64)
    T = J - I - 2 * P
    return n, P, J, I, T


def label_vector(n, a, b):
    x = np.ones(n, dtype=np.int64)
    x[a] -= 2
    x[b] -= 2
    return x


def class_counts_formula(m):
    return {(1, 1): 2 * m * (m - 1), (1, 0): 4 * m * (m - 1) * (m - 2), (0, 2): m * (m - 1),
            (0, 1): 4 * m * (m - 1) * (m - 2), (0, 0): 2 * m * (m - 1) * (m - 2) * (m - 3)}


def alpha_beta(a1, b1, a2, b2):
    al = (a1 == a2) + (a1 == b2) + (b1 == a2) + (b1 == b2)
    be = ((a1 ^ 1) == a2) + ((a1 ^ 1) == b2) + ((b1 ^ 1) == a2) + ((b1 ^ 1) == b2)
    return al, be


def part_C():
    print('\nC. Graph-free local structure modulo 7')
    for m in [7, 56, 497, 2, 11]:
        seven = (m % 7 == 0)
        tag = '' if seven else '   [negative control]'
        n, P, J, I, T = local_model(m)
        Tinv = (5 * I + 4 * P + 3 * J) % 7
        prod_is_I = not (matmul_mod(T, Tinv, 7) - I).any()
        if seven:
            check(f'm={m}: T (5I + 4P + 3J) = I mod 7', prod_is_I)
        else:
            check(f'm={m}: T (5I + 4P + 3J) != I mod 7{tag}', not prod_is_I)
        rk, det7 = rank_det_mod(T, 7)
        det_formula = (2 * m - 3) * (-3) ** (m - 1)
        check(f'm={m}: det T = (2m-3)(-3)^(m-1) = {det_formula % 7} mod 7 (elimination: rank {rk}, det {det7})',
              rk == n and det7 == det_formula % 7)
        if seven:
            typ = legendre((-1) ** m * det7, 7)
            disc = (-1) ** m * det7 % 7
            print(f'     m={m}: the 2m-space spanned by N[v] is {"hyperbolic" if typ == 1 else "elliptic"}'
                  f' (discriminant (-1)^m det = {disc} is a {"square" if typ == 1 else "non-square"} mod 7)')
        # the relation 4 e_v + 1_{N(v)} in ker S: values at z = v, z in N(v), z at distance 2
        vals = [(-2 * m) % 7, (2 * m - 7) % 7, (2 * m) % 7]
        if seven:
            check(f'm={m}: relation 4 y_v + sum y_x = 0 (values at v, N(v), distance 2: {vals})', vals == [0, 0, 0])
        else:
            check(f'm={m}: relation fails{tag} (values {vals})', vals != [0, 0, 0])
        # isotropy of distinguished codewords and the fractional-theorem congruence
        v = 2 * m * m + 1
        norm = (16 * 2 * m + 9 * (v - 1 - 2 * m)) % 7
        if seven:
            check(f'm={m}: distinguished codewords are isotropic (norm {norm} mod 7)', norm == 0)
        else:
            check(f'm={m}: distinguished codewords not isotropic{tag} (norm {norm} mod 7)', norm != 0)
        if not seven:
            continue
        # projections of distance-2 vertices and the five product classes
        labels = [(a, b) for a in range(n) for b in range(a + 1, n) if a // 2 != b // 2]
        assert len(labels) == 2 * m * (m - 1)
        rng = random.Random(m)
        if m <= 56:
            sample = labels
        else:
            # random labels, plus partners of each kind so that all five classes occur often
            base = rng.sample(labels, 1500)
            extra = []
            for (a, b) in base[:300]:
                c = rng.choice([x for x in range(n) if x // 2 not in (a // 2, b // 2)])
                extra.append(tuple(sorted((a ^ 1, b ^ 1))))     # alpha 0, beta 2 (the anti-partner)
                extra.append(tuple(sorted((a, c))))             # alpha 1, beta 0
                extra.append(tuple(sorted((a ^ 1, c))))         # alpha 0, beta 1
                extra.append(tuple(sorted((a, b ^ 1))))         # alpha 1, beta 1
            sample = list(dict.fromkeys(base + extra))
        L = np.array(sample, dtype=np.int64)
        B = np.ones((len(sample), n), dtype=np.int64)
        B[np.arange(len(sample)), L[:, 0]] -= 2
        B[np.arange(len(sample)), L[:, 1]] -= 2
        BT = matmul_mod(B, Tinv, 7)
        norms = (np.einsum('ij,ij->i', BT.astype(np.float64), B.astype(np.float64)).round().astype(np.int64)) % 7
        check(f'm={m}: every distance-2 vertex projects with norm 2 (residual norm 5) [{len(sample)} labels]',
              set(norms.tolist()) == {2})
        counts, bad, done = Counter(), 0, 0
        blk = 500
        for i0 in range(0, len(sample), blk):
            Wb = matmul_mod(BT[i0:i0 + blk], B.T, 7)
            a1, b1 = L[i0:i0 + blk, 0][:, None], L[i0:i0 + blk, 1][:, None]
            a2, b2 = L[:, 0][None, :], L[:, 1][None, :]
            al = (a1 == a2).astype(int) + (a1 == b2) + (b1 == a2) + (b1 == b2)
            be = ((a1 ^ 1) == a2).astype(int) + ((a1 ^ 1) == b2) + ((b1 ^ 1) == a2) + ((b1 ^ 1) == b2)
            pred = (4 + 6 * al + 2 * be) % 7
            idx_i = np.arange(i0, min(i0 + blk, len(sample)))[:, None]
            upper = idx_i < np.arange(len(sample))[None, :]
            bad += int(((Wb != pred) & upper).sum())
            for (x, y) in [(1, 1), (1, 0), (0, 2), (0, 1), (0, 0)]:
                counts[(x, y)] += int(((al == x) & (be == y) & upper).sum())
            done += int(upper.sum())
        check(f'm={m}: w0.w0\' = 4 + 6 alpha + 2 beta mod 7 on all {done} pairs checked', bad == 0)
        vals = {k: (4 + 6 * k[0] + 2 * k[1]) % 7 for k in counts}
        print(f'     m={m}: classes (alpha,beta): value mod 7, pairs ' +
              ', '.join(f'{k}: {vals[k]}, {counts[k]}' for k in sorted(counts, reverse=True)))
        if m <= 56:
            check(f'm={m}: class counts equal the closed forms {class_counts_formula(m)}',
                  dict(counts) == class_counts_formula(m))
        # fractional theorem: two distinguished codewords w (0 at i, 4 on B, 3 elsewhere) and w' (0 at l, 4 on
        # B', 3 elsewhere) have w.w' = |B n B'| + 12m - 3a + 9v - 18 exactly, a = [l in B] + [i in B'].
        # With 7 | m the constant is 5 mod 7, so w.w' = 0 iff |B n B'| = 2 + 3a (mod 7). Direct sparse dot
        # products on configurations with prescribed overlap and prescribed a.
        bad_exact, bad_mod, seen_cases = 0, 0, set()
        for _ in range(300):
            i, l = rng.sample(range(v), 2)
            a1, a2 = rng.randrange(2), rng.randrange(2)
            n44 = rng.randrange(0, 2 * m - max(a1, a2) + 1)
            pool = iter(x for x in rng.sample(range(v), min(v, 8 * m + 8)) if x not in (i, l))
            C = {next(pool) for _ in range(n44)}
            BB = set(C) | ({l} if a1 else set())
            while len(BB) < 2 * m:
                BB.add(next(pool))
            BBp = set(C) | ({i} if a2 else set())
            while len(BBp) < 2 * m:
                BBp.add(next(pool))
            special = BB | BBp | {i, l}

            def entry(x, S0, z0):
                return 0 if x == z0 else (4 if x in S0 else 3)
            dot = sum(entry(x, BB, i) * entry(x, BBp, l) for x in special) + 9 * (v - len(special))
            a = a1 + a2
            bad_exact += int(dot != len(BB & BBp) + 12 * m - 3 * a + 9 * v - 18)
            bad_mod += int((dot % 7 == 0) != ((len(BB & BBp) - 2 - 3 * a) % 7 == 0))
            seen_cases.add((a, len(BB & BBp) % 7))
        check(f'm={m}: w.w\' = |B n B\'| + 12m - 3a + 9v - 18 exactly; constant = {(12 * m + 9 * v - 18) % 7} mod 7;'
              f' w.w\' = 0 iff |B n B\'| = 2 + 3a ({len(seen_cases)} (a, overlap mod 7) cases)',
              bad_exact == 0 and bad_mod == 0 and (12 * m + 9 * v - 18) % 7 == 5)
        # bounds: Gerzon (GIJM Prop 2.9) and local structure from below, GIJM Thm 4.6(d) and Prop 2.4 above
        P_ = params(m)
        gz = next(dd for dd in range(1, 10 ** 6) if dd * (dd + 1) // 2 >= v)
        check(f'm={m}: Gerzon gives g7 >= {gz} = 2m; local structure gives g7 >= 2m+1 = {2 * m + 1};'
              f' upper bounds g = {P_["g"]} < m^2 = {m * m}', gz == 2 * m and P_['g'] < m * m)


# ---------------------------------------------------------------------------------------------------------
# D. Real graphs
# ---------------------------------------------------------------------------------------------------------

def srg_params(A):
    n = A.shape[0]
    k = set(A.sum(axis=1).tolist())
    A2 = A @ A
    off = ~np.eye(n, dtype=bool)
    lam = set(A2[(A == 1) & off].tolist())
    mu = set(A2[(A == 0) & off].tolist())
    return k, lam, mu


def paley9():
    V = [(i, j) for i in range(3) for j in range(3)]
    A = np.array([[int(x != y and (x[0] == y[0] or x[1] == y[1])) for y in V] for x in V], dtype=np.int64)
    return A


def bvls():
    p = 3
    g = [p - 1, 0, 1, p - 1, 1, 1]      # -1 + x^2 - x^3 + x^4 + x^5 divides x^11 - 1 over F_3 (Golay)

    def reduce(c):
        c = list(c) + [0] * max(0, 11 - len(c))
        for deg in range(len(c) - 1, 4, -1):
            q = c[deg] % p
            if q:
                for i, gi in enumerate(g):
                    c[deg - 5 + i] = (c[deg - 5 + i] - q * gi) % p
        return tuple(x % p for x in c[:5])

    conn = set()
    for i in range(11):
        mono = [0] * 11
        mono[i] = 1
        r = reduce(mono)
        conn.add(r)
        conn.add(tuple((-x) % p for x in r))
    V = list(itertools.product(range(p), repeat=5))
    idx = {x: t for t, x in enumerate(V)}
    A = np.zeros((243, 243), dtype=np.int64)
    for x in V:
        for c in conn:
            A[idx[x], idx[tuple((a + b) % p for a, b in zip(x, c))]] = 1
    return A


def petersen():
    V = list(itertools.combinations(range(5), 2))
    return np.array([[int(not set(x) & set(y)) for y in V] for x in V], dtype=np.int64)


def g147():
    p = 7
    NI = [(1, 0), (5, 6), (4, 4), (5, 1), (1, 4), (6, 6), (6, 0)]
    E1 = ((0, 0), 0)

    def mul(a, b):
        (v, k), (w, l) = a, b
        f = pow(4, k, p)
        return (((v[0] + f * w[0]) % p, (v[1] + f * w[1]) % p), (k + l) % 3)

    G = [(n, 1) for n in NI]
    X = G + [mul(x, x) for x in G]
    seen, q = {E1: 0}, deque([E1])
    while q:
        a = q.popleft()
        for x in X:
            b = mul(a, x)
            if b not in seen:
                seen[b] = len(seen)
                q.append(b)
    V = list(seen)
    A = np.zeros((len(V), len(V)), dtype=np.int64)
    for a in V:
        for x in X:
            A[seen[a], seen[mul(a, x)]] = 1
    return A


def seidel(A):
    n = A.shape[0]
    return np.ones((n, n), dtype=np.int64) - np.eye(n, dtype=np.int64) - 2 * A


def bordered(S):
    n = S.shape[0]
    B = np.zeros((n + 1, n + 1), dtype=np.int64)
    B[0, 1:] = 1
    B[1:, 0] = 1
    B[1:, 1:] = S
    return B


def descendant_degrees(A, x):
    n = A.shape[0]
    Nx = A[x].astype(bool)
    keep = [y for y in range(n) if y != x]
    D = A.copy()
    for y in range(n):
        for z in range(n):
            if y != z and Nx[y] != Nx[z]:
                D[y, z] = 1 - D[y, z]
    D = D[np.ix_(keep, keep)]
    return Counter(D.sum(axis=1).tolist()), D


def smith_diagonal(M):
    """Invariant factors of an integer matrix (sympy's Smith normal form)."""
    from sympy import Matrix
    from sympy.matrices.normalforms import smith_normal_form
    D = smith_normal_form(Matrix(np.asarray(M).tolist()))
    return [abs(int(D[i, i])) for i in range(min(D.shape))]


def zmod_span_size(rows, mod):
    seen = {tuple([0] * len(rows[0]))}
    frontier = list(seen)
    gens = [tuple(int(x) % mod for x in r) for r in rows]
    while frontier:
        new = []
        for u in frontier:
            for g in gens:
                w = tuple((a + b) % mod for a, b in zip(u, g))
                if w not in seen:
                    seen.add(w)
                    new.append(w)
        frontier = new
    return seen


def random_regular(n, k, rng, swaps=20000):
    """A k-regular graph on n vertices: the circulant C_n(1..k/2), then random degree-preserving edge switches."""
    A = np.zeros((n, n), dtype=np.int64)
    for x in range(n):
        for t in range(1, k // 2 + 1):
            A[x, (x + t) % n] = A[(x + t) % n, x] = 1
    edges = [(x, y) for x in range(n) for y in range(x + 1, n) if A[x, y]]
    for _ in range(swaps):
        i, j = rng.randrange(len(edges)), rng.randrange(len(edges))
        (a, b), (c, d) = edges[i], edges[j]
        if rng.random() < 0.5:
            c, d = d, c
        if len({a, b, c, d}) < 4 or A[a, d] or A[c, b]:
            continue
        A[a, b] = A[b, a] = A[c, d] = A[d, c] = 0
        A[a, d] = A[d, a] = A[c, b] = A[b, c] = 1
        edges[i], edges[j] = (min(a, d), max(a, d)), (min(c, b), max(c, b))
    assert set(A.sum(axis=1).tolist()) == {k} and not np.diag(A).any()
    return A


def local_checks_at(A, base, m):
    """Local identities at a base vertex, for a graph whose radius-2 structure is that of a member."""
    S = seidel(A)
    n = A.shape[0]
    dist = {base: 0}
    q = deque([base])
    while q:
        a = q.popleft()
        for b in np.nonzero(A[a])[0]:
            b = int(b)
            if b not in dist:
                dist[b] = dist[a] + 1
                q.append(b)
    N1 = [x for x in range(n) if dist.get(x) == 1]
    N2 = [x for x in range(n) if dist.get(x) == 2]
    N3 = [x for x in range(n) if dist.get(x) == 3]
    # order N(v) so that line-mates are 2i, 2i+1
    order, used = [], set()
    for x in N1:
        if x in used:
            continue
        mate = [y for y in N1 if A[x, y]]
        assert len(mate) == 1
        order += [x, mate[0]]
        used |= {x, mate[0]}
    pos = {x: i for i, x in enumerate(order)}
    nn = len(order)
    T = S[np.ix_(order, order)]
    Pm = np.zeros((nn, nn), dtype=np.int64)
    for i in range(nn):
        Pm[i, i ^ 1] = 1
    Tinv = (5 * np.eye(nn, dtype=np.int64) + 4 * Pm + 3 * np.ones((nn, nn), dtype=np.int64)) % 7
    ok_inv = not (matmul_mod(T, Tinv, 7) - np.eye(nn, dtype=np.int64)).any()
    c = np.zeros(n, dtype=np.int64)
    c[base] = 4
    c[N1] = 1
    Sc = (S @ c) % 7
    ok_rel_ball = not Sc[[base] + N1 + N2].any()
    rel3 = Counter(Sc[N3].tolist())
    labels = []
    for z in N2:
        com = [pos[x] for x in N1 if A[z, x]]
        labels.append(tuple(sorted(com)))
    ok_labels = all(len(l) == 2 and l[0] // 2 != l[1] // 2 for l in labels)
    Bm = S[np.ix_(N2, order)]
    BT = matmul_mod(Bm, Tinv, 7)
    W = matmul_mod(BT, Bm.T, 7)
    ok_norm = set(np.diag(W).tolist()) == {2}
    counts, bad = Counter(), 0
    for i in range(len(N2)):
        for j in range(i + 1, len(N2)):
            al, be = alpha_beta(*labels[i], *labels[j])
            counts[(al, be)] += 1
            bad += int(W[i, j] != (4 + 6 * al + 2 * be) % 7)
    return dict(ok_inv=ok_inv, ok_rel_ball=ok_rel_ball, rel3=rel3, ok_labels=ok_labels, ok_norm=ok_norm,
                counts=dict(counts), bad=bad, sizes=(len(N1), len(N2), len(N3)))


def part_D():
    print('\nD. Real graphs')
    J = lambda n: np.ones((n, n), dtype=np.int64)
    I = lambda n: np.eye(n, dtype=np.int64)
    for name, A, m in [('Paley(9)', paley9(), 2), ('BvLS', bvls(), 11)]:
        n = A.shape[0]
        k, lam, mu = srg_params(A)
        check(f'{name}: srg({n}, {k}, {lam}, {mu})', k == {2 * m} and lam == {1} and mu == {2})
        S = seidel(A)
        P = params(m)
        c = 2 * m * m - 8 * m + 7
        S2 = S @ S
        check(f'{name}: S^2 = {P["d"] ** 2} I + {c} J exactly', (S2 == P['d'] ** 2 * I(n) + c * J(n)).all())
        check(f'{name}: S^2 != 0 mod 7   [negative control]', (S2 % 7).any())
        check(f'{name}: S^2 = -J mod 3 (unbordered, 3 | v)', not ((S2 + J(n)) % 3).any())
        B = bordered(S)
        B2 = B @ B
        check(f'{name}: bordered B^2 = 0 mod 9 (hence mod 3): a (0,1,0)-ETF of {n + 1} vectors over F_3',
              not (B2 % 9).any())
        degs, _ = descendant_degrees(A, 0)
        expect = Counter({2 * m * m - 4 * m + 3: 2 * m, 4 * m - 4: 2 * m * m - 2 * m})
        check(f'{name}: descendant at a vertex has degrees {dict(degs)} = formula {dict(expect)}', degs == expect)
    # Petersen at 3: S^2 = 9I, 3 does not divide 10
    A = petersen()
    S = seidel(A)
    check('Petersen: S^2 = 9I', ((S @ S) == 9 * I(10)).all())
    sd = smith_diagonal(S)
    g = sum(1 for x in sd if x % 3)
    pattern = Counter(min(2, (0 if x % 3 else (1 if x % 9 else 2))) for x in sd)
    check(f'Petersen: Smith form over Z {sorted(sd)}: 3-adic pattern 1^{pattern[0]} 3^{pattern[1]} 9^{pattern[2]}'
          f' with #1 = #9 = rank_3 S = {rank_det_mod(S, 3)[0]}',
          pattern[0] == pattern[2] == rank_det_mod(S, 3)[0] and pattern[1] == 10 - 2 * pattern[0])
    M = zmod_span_size(S.tolist(), 9)
    selforth = not ((S @ S.T) % 9).any()
    check(f'Petersen: the Z/9 row module has {len(M)} = 3^10 elements and is self-orthogonal: self-dual',
          len(M) == 3 ** 10 and selforth)
    Am1 = A - I(10)
    r1 = rank_det_mod(Am1, 3)[0]
    r2 = rank_det_mod(Am1 @ Am1, 3)[0]
    check(f'Petersen: (A - I)^2 = J mod 3; rank_3(A - I) = {r1} = g + 1, rank_3((A - I)^2) = {r2}',
          not ((Am1 @ Am1 - J(10)) % 3).any() and r1 == g + 1 and r2 == 1)
    degs, D = descendant_degrees(A, 0)
    k, lam, mu = srg_params(D)
    check(f'Petersen two-graph descendant: srg(9, {k}, {lam}, {mu}); mod-3 prediction k = (n\'-1)/2 = 1,'
          f' lambda = (n\'-1)/4 - 1 = 1, mu = (n\'-1)/4 = 2', k == {4} and lam == {1} and mu == {2})
    # G_147: radius-2 structure of a 99-graph, diameter 3
    A = g147()
    k, lam, mu_all = srg_params(A)
    R = local_checks_at(A, 0, 7)
    check(f'G147: 147 vertices, valency {k}, layers {R["sizes"]}', A.shape[0] == 147 and k == {14}
          and R['sizes'] == (14, 84, 48))
    check('G147: local inverse T^-1 = 5I + 4P + 3J mod 7 at the identity', R['ok_inv'])
    check('G147: the relation 4e_v + 1_N(v) is killed by S at all 99 vertices of the 2-ball', R['ok_rel_ball'])
    check(f'G147: the relation fails at every distance-3 vertex (values mod 7: {dict(R["rel3"])})',
          R['rel3'] == Counter({4: 48}))
    check('G147: distance-2 labels are pairs on distinct lines; projections have norm 2', R['ok_labels'] and R['ok_norm'])
    check(f'G147: product classes {R["counts"]} = closed forms, values 4 + 6 alpha + 2 beta',
          R['bad'] == 0 and R['counts'] == class_counts_formula(7))
    # random 14-regular graphs on 99 vertices: the criterion must fail
    rng = random.Random(99)
    nz = []
    for _ in range(5):
        A = random_regular(99, 14, rng)
        S = seidel(A)
        nz.append(int(((S @ S) % 7 != 0).sum()))
    check(f'random 14-regular graphs on 99 vertices: S^2 != 0 mod 7 (nonzero entries: {nz})', all(x > 0 for x in nz))


def main():
    print('Uniform mod-7 theory of srg(2m^2+1, 2m, 1, 2): exact checks')
    part_A()
    part_B()
    part_C()
    part_D()
    print('\nSUMMARY:', 'all checks PASS' if not FAILS else f'{len(FAILS)} FAIL: {FAILS}')
    sys.exit(1 if FAILS else 0)


if __name__ == '__main__':
    main()
