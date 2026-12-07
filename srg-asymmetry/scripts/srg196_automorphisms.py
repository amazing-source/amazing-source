"""Automorphisms of a diamond-free srg(196,39,2,9)  (PQ_NONEXISTENCE.md §8.1, item 9).

Part 1 checks the residual Gram formula exactly; part 2 is the exhaustive orbit check for prime orders 5, 7, 11, 13
at a fixed vertex; part 3 is the character computation for fixed-point-free automorphisms of order 7.
Usage: python3 srg196_automorphisms.py          (a few minutes)
"""

# Part 1 ----------------------------------------------------------------------------------------------------
import random
from fractions import Fraction as Fr
def E(a, b, adj): return 156 if a == b else (-40 if adj(a, b) else 9)      # 637 * E_-10
def solve(A, b):                                                            # exact Gaussian elimination
    n = len(A); M = [row[:] + [bb] for row, bb in zip(A, b)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0); M[c], M[p] = M[p], M[c]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c] / M[c][c]; M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [M[r][n] / M[r][r] for r in range(n)]
def rank(A):
    M = [row[:] for row in A]; r = 0
    for c in range(len(M[0])):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c] / M[r][c]; M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        r += 1
    return r
random.seed(1)
NX = ['x'] + [(l, p) for l in range(13) for p in range(3)]
def adj0(a, b): return a == 'x' or b == 'x' or a[0] == b[0]
A = [[Fr(E(a, b, adj0)) for b in NX] for a in NX]
k = [Fr(10)] + [Fr(1)] * 39
assert all(sum(A[i][j] * k[j] for j in range(40)) == 0 for i in range(40))
print('(B) rank E[N[x],N[x]] =', rank(A), '; kernel contains 10 e_x + chi_N(x)')
Areg = [[A[i][j] + k[i] * k[j] for j in range(40)] for i in range(40)]   # invertible; same solutions on range(A)
for trial in range(40):
    pats = [{l: random.randrange(3) for l in random.sample(range(13), 9)} for _ in range(2)]
    uw = random.random() < 0.5
    cols = []
    for pat in pats:
        cols.append([Fr(9)] + [Fr(-40 if pat.get(l) == p else 9) for (l, p) in NX[1:]])
    assert all(sum(c[i] * k[i] for i in range(40)) == 0 for c in cols)     # columns lie in range(A)
    sol = [solve(Areg, c) for c in cols]
    def schur(i, j, Euw): return Fr(52, 637) * (Euw - sum(sol[i][t] * cols[j][t] for t in range(40)))
    m00, m11, m01 = schur(0, 0, 156), schur(1, 1, 156), schur(0, 1, -40 if uw else 9)
    C = sum(1 for l in pats[0] if pats[1].get(l) == pats[0][l]); L = sum(1 for l in pats[0] if l in pats[1])
    assert (m00, m11, m01) == (3, 3, 9 - 4 * uw - C - L), (m00, m11, m01, uw, C, L)
print('(A) residual Gram = 9 - 4[u~w] - C - L with norms 3: verified exactly on 40 random configurations')

# Part 2 ----------------------------------------------------------------------------------------------------
import itertools, numpy as np
LAB = np.array(list(itertools.product(range(3), repeat=9)), dtype=np.int8)     # 19683 labelings
def analyse(p, a):
    b = 13 - p * a
    cyc = lambda l: l // p if l < p * a else None
    def sh(l, k): c = l // p; return c * p + (l - c * p - k) % p                 # line l - k inside its cycle
    moved_ok, fixed_ok, worst = 0, 0, None
    for S in itertools.combinations(range(13), 9):
        pos = {l: i for i, l in enumerate(S)}
        f = sum(1 for l in S if cyc(l) is None)
        Ck = np.full((len(LAB), p - 1), f, dtype=np.int16); Lk = np.full(p - 1, f, dtype=np.int16)
        for k in range(1, p):
            for l in S:
                if cyc(l) is None: continue
                l2 = sh(l, k)
                if l2 in pos:
                    Lk[k - 1] += 1
                    Ck[:, k - 1] += (LAB[:, pos[l]] == LAB[:, pos[l2]])
        CL = Ck + Lk[None, :]
        invariant_S = all(sh(l, 1) in pos for l in S if cyc(l) is not None)
        if invariant_S:
            const = np.ones(len(LAB), bool)
            for l in S:
                if cyc(l) is not None: const &= LAB[:, pos[l]] == LAB[:, pos[sh(l, 1)]]
            fixed_ok += int(const.sum()); moved = ~const
        else:
            moved = np.ones(len(LAB), bool)
        if p - 1 > 9:                                                            # rational: all M_k = 3
            ok = moved & np.all(CL == 6, axis=1)
        else:
            a0 = (CL >= 6) & (CL <= 12)                                          # non-adjacent allowed
            a1 = (CL >= 2) & (CL <= 8) & (Ck <= 2)                               # adjacent allowed
            M = np.where(a0, 9 - CL, np.where(a1, 5 - CL, -99))                  # best (largest) admissible M_k
            ok = moved & np.all(a0 | a1, axis=1) & (M.sum(axis=1) >= -3)
            s = M.sum(axis=1)[moved & np.all(a0 | a1, axis=1)]
            if len(s): worst = max(worst if worst is not None else -999, int(s.max()))
        moved_ok += int(ok.sum())
    return b, moved_ok, fixed_ok, worst
for p in (5, 7, 11, 13):
    for a in range(1, 13 // p + 1):
        b, mv, fx, worst = analyse(p, a)
        if mv == 0: verdict = 'IMPOSSIBLE (every u in Delta(x) fixed)'
        elif fx == 0 and 156 % p: verdict = f'IMPOSSIBLE (no u can be fixed, but {p} does not divide 156)'
        else: verdict = 'not excluded'
        extra = '' if worst is None else f', largest admissible sum of M_k = {worst}'
        print(f'p = {p:2d}: {a} cycle(s) of lines + {b:2d} fixed lines: admissible moved u: {mv}, fixed u: {fx}{extra} -> {verdict}', flush=True)

# Part 3: g of order 7 without fixed vertices. a1 = #{v : g v ~ v} = 7m, m = number of orbits whose connection set
# contains +-1. tr(g | E_-10) = (156 a0 - 40 a1 + 9 a2)/637 must be an integer; with a0 = 0 it is (36 - a1)/13.
for m in range(29):
    a1 = 7 * m
    if (36 - a1) % 13 == 0:
        t = (36 - a1) // 13; d = (48 - t) // 7; c = 48 - 6 * d
        assert c - d == t and c + 6 * d == 48
        note = 'impossible: every orbit sum of E_-10 vectors would vanish, forcing 210 - 49 d_O = 0' if c == 0 else 'possible'
        print(f'order 7, fixed-point-free: m = {m}, trace on E_-10 = {t}, fixed space of g on E_-10 has dim {c}: {note}')
