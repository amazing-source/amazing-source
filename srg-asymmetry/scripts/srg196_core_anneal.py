"""Calibration experiment (not a proof): can the edge core of a diamond-free srg(196,39,2,9) fit in 9 dimensions?

Edge x ~ b on the line L_i.  P = N(b) \\ L_i (36 points on the 12 other lines through b), Q = N(x) \\ L_i (36 points on
the 12 other lines through x).  The bipartite adjacency between P and Q is a 12 x 12 array of 3 x 3 partial
permutation blocks (rows = lines through b, columns = lines through x); this script treats the fully balanced
case, every block of rank 2.  Residual Grams (PQ_NONEXISTENCE.md §8.1):
    M_P(p,p') = 3 (p = p'), 3 - s (same line), 7 - s - a (different lines),
    s = number of column groups where both p and p' have a neighbour, a = common neighbours in Q;
and M_Q symmetrically.  A real graph needs both M_P and M_Q positive semidefinite of rank <= 9.  Simulated
annealing minimises f = sum of squares of the eigenvalues beyond the 9th (plus negative ones) of both matrices.
f = 0 would be a candidate core; a clearly positive floor is evidence that none exists.
Usage: python3 srg196_core_anneal.py [restarts] [steps] [seed]
"""
import sys
import numpy as np


def random_state(rng):
    # rmiss[k][j]: missing P-point (0..2) of block (k,j); each value 4 times per row
    # cmiss[k][j]: missing Q-point (0..2) of block (k,j); each value 4 times per column
    rmiss = np.array([rng.permutation([0] * 4 + [1] * 4 + [2] * 4) for _ in range(12)])
    cmiss = np.array([rng.permutation([0] * 4 + [1] * 4 + [2] * 4) for _ in range(12)]).T.copy()
    bit = rng.integers(0, 2, size=(12, 12))
    return rmiss, cmiss, bit


def adjacency(rmiss, cmiss, bit):
    N = np.zeros((36, 36), np.int64)
    for k in range(12):
        for j in range(12):
            rp = [r for r in range(3) if r != rmiss[k, j]]
            cq = [c for c in range(3) if c != cmiss[k, j]]
            if bit[k, j]:
                cq = cq[::-1]
            for r, c in zip(rp, cq):
                N[3 * k + r, 3 * j + c] = 1
    return N


def gram(N):
    """Residual Gram on the row side of N (36 x 36 biadjacency, groups of 3 on both sides)."""
    G = N.reshape(36, 12, 3).sum(2)            # 36 x 12: does the row point meet column group j
    s = G @ G.T
    a = N @ N.T
    line = np.arange(36) // 3
    same = line[:, None] == line[None, :]
    M = np.where(same, 3 - s, 7 - s - a)
    np.fill_diagonal(M, 3)
    return M.astype(float)


def badness(M):
    ev = np.sort(np.linalg.eigvalsh(M))[::-1]
    return float((ev[9:] ** 2).sum() + (np.minimum(ev[:9], 0) ** 2).sum())


def f(state):
    N = adjacency(*state)
    return badness(gram(N)) + badness(gram(N.T))


def anneal(rng, steps, T0=40.0, T1=0.05):
    st = random_state(rng)
    cur = f(st); best = cur
    for t in range(steps):
        T = T0 * (T1 / T0) ** (t / steps)
        rmiss, cmiss, bit = (x.copy() for x in st)
        mv = rng.integers(3)
        if mv == 0:                           # swap missing P-points of two blocks in one row
            k = rng.integers(12); j1, j2 = rng.choice(12, 2, replace=False)
            rmiss[k, j1], rmiss[k, j2] = rmiss[k, j2], rmiss[k, j1]
        elif mv == 1:                         # swap missing Q-points of two blocks in one column
            j = rng.integers(12); k1, k2 = rng.choice(12, 2, replace=False)
            cmiss[k1, j], cmiss[k2, j] = cmiss[k2, j], cmiss[k1, j]
        else:
            k, j = rng.integers(12, size=2); bit[k, j] ^= 1
        new = (rmiss, cmiss, bit); val = f(new)
        if val <= cur or rng.random() < np.exp((cur - val) / T):
            st, cur = new, val
            best = min(best, cur)
    return best, cur


def main(restarts=4, steps=40000, seed=1):
    rng = np.random.default_rng(seed)
    st = random_state(rng)
    print('random balanced core: f =', round(f(st), 1))
    for r in range(restarts):
        best, last = anneal(rng, steps)
        print(f'restart {r}: best f = {best:.3f}', flush=True)


if __name__ == '__main__' and not (len(sys.argv) > 4 and sys.argv[4] == 'general'):
    main(*[int(x) for x in sys.argv[1:]])


def block_ok(N, k, j):
    B = N[3 * k:3 * k + 3, 3 * j:3 * j + 3]
    return B.sum(0).max() <= 1 and B.sum(1).max() <= 1


def anneal_general(rng, steps, T0=40.0, T1=0.05):
    """Edge-switch annealing over all cores: every block a partial permutation, all degrees 8 (unbalanced allowed)."""
    N = adjacency(*random_state(rng))
    cur = badness(gram(N)) + badness(gram(N.T)); best = cur; bestN = N.copy()
    for t in range(steps):
        T = T0 * (T1 / T0) ** (t / steps)
        E = np.argwhere(N == 1)
        (p, q), (p2, q2) = E[rng.choice(len(E), 2, replace=False)]
        if p == p2 or q == q2 or N[p, q2] or N[p2, q]:
            continue
        N2 = N.copy(); N2[p, q] = N2[p2, q2] = 0; N2[p, q2] = N2[p2, q] = 1
        if not (block_ok(N2, p // 3, q2 // 3) and block_ok(N2, p2 // 3, q // 3)):
            continue
        val = badness(gram(N2)) + badness(gram(N2.T))
        if val <= cur or rng.random() < np.exp((cur - val) / T):
            N, cur = N2, val
            if cur < best:
                best, bestN = cur, N.copy()
    return best, bestN


if __name__ == '__main__' and len(sys.argv) > 4 and sys.argv[4] == 'general':
    rng = np.random.default_rng(int(sys.argv[3]))
    for r in range(int(sys.argv[1])):
        best, bestN = anneal_general(rng, int(sys.argv[2]))
        ranks = [int(x) for x in bestN.reshape(12, 3, 12, 3).sum((1, 3)).ravel()]
        from collections import Counter
        print(f'general restart {r}: best f = {best:.3f}; block ranks {dict(Counter(ranks))}', flush=True)
