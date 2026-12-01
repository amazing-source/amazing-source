"""Positivity experiments on the edge core of a putative diamond-free srg(196,39,2,9)  (PQ_NONEXISTENCE.md §8.1).

Heuristic search (simulated annealing), NOT a proof.  A real graph needs, at every edge x ~ b, both residual Grams
M_P, M_Q (srg196_core_anneal.py) positive semidefinite, in particular the 12 x 12 miss-space Grams
K = Mu^T M Mu (Gram of Y_j = sum of the core points missing line j), for which the closed formula
    K = 64 I - (T_Q + 4I)^2 + 384 J - B_beta        (balanced cores; verified)
holds, T_Q = together-counts of the row partitions, B_beta = sum_q beta(q) beta(q)^T, beta_j(q) = # neighbours of q
missing group j.  Objectives minimised: 'psd' = squared negative eigenvalues of M_P and M_Q; 'K' = same for the
two K's; 'diag' = negative diagonal entries of the two K's (|Y_j|^2 >= 0 only).
Usage: python3 srg196_core_psd.py [objective] [seeds] [steps]
"""
import sys
import numpy as np
import srg196_core_anneal as c


def miss(NN):
    return 1 - NN.reshape(36, 12, 3).sum(2)


def neg2(ev):
    return float((np.minimum(ev, 0) ** 2).sum())


OBJ = {
    'psd': lambda N: neg2(np.linalg.eigvalsh(c.gram(N))) + neg2(np.linalg.eigvalsh(c.gram(N.T))),
    'K': lambda N: sum(neg2(np.linalg.eigvalsh(miss(X).T @ c.gram(X) @ miss(X))) for X in (N, N.T)),
    'diag': lambda N: sum(neg2(np.diag(miss(X).T @ c.gram(X) @ miss(X))) for X in (N, N.T)),
}


def run(obj, seed, steps, T0):
    rng = np.random.default_rng(seed); g = lambda s: OBJ[obj](c.adjacency(*s))
    st = c.random_state(rng); cur = g(st); best, bst = cur, st
    for t in range(steps):
        T = T0 * (0.01 / T0) ** (t / steps)
        rm, cm, bit = (x.copy() for x in st); mv = rng.integers(3)
        if mv == 0:
            k = rng.integers(12); j1, j2 = rng.choice(12, 2, replace=False); rm[k, j1], rm[k, j2] = rm[k, j2], rm[k, j1]
        elif mv == 1:
            j = rng.integers(12); k1, k2 = rng.choice(12, 2, replace=False); cm[k1, j], cm[k2, j] = cm[k2, j], cm[k1, j]
        else:
            k, j = rng.integers(12, size=2); bit[k, j] ^= 1
        new = (rm, cm, bit); v = g(new)
        if v <= cur or rng.random() < np.exp((cur - v) / T):
            st, cur = new, v
            if cur < best:
                best, bst = cur, new
    N = c.adjacency(*bst)
    return best, np.linalg.eigvalsh(c.gram(N))[0], min(np.linalg.eigvalsh(miss(X).T @ c.gram(X) @ miss(X))[0] for X in (N, N.T))


def main(obj='psd', seeds=2, steps=25000):
    T0 = {'psd': 20, 'K': 2000, 'diag': 200}[obj]
    for s in range(1, seeds + 1):
        best, lmM, lmK = run(obj, s, steps, T0)
        print(f'{obj} seed {s}: best objective {best:.1f}; lambda_min(M_P) {lmM:.2f}; min lambda_min(K) {lmK:.2f}', flush=True)


if __name__ == '__main__':
    a = sys.argv[1:]
    main(a[0] if a else 'psd', int(a[1]) if len(a) > 1 else 2, int(a[2]) if len(a) > 2 else 25000)
