"""Search for a universal dual certificate against the edge core of a diamond-free srg(196,39,2,9).

In a real graph M_P and M_Q (srg196_core_anneal.py) are positive semidefinite, so <Lambda, M> >= 0 for every positive
semidefinite Lambda.  Candidate Lambdas are built canonically from the core (G = Mu Mu^T, the miss Gram; A2 = N N^T,
the common-neighbour Gram; products), on both sides.  A nonnegative combination sum_i c_i <Lambda_i, M> that is
negative for EVERY core proves nonexistence (each term has a counting formula).  Cutting-plane loop: an LP chooses c
on a pool of cores; simulated annealing then maximises the combination over cores; violators join the pool.
Usage: python3 srg196_certificate_search.py [rounds] [anneal_steps]
"""
import sys
import numpy as np
from scipy.optimize import linprog
import srg196_core_anneal as c
import srg196_core_psd as cp

TERMS = ['G', 'G2', 'G3', 'A2', 'A2sq', 'GA2G', 'A2GA2', '(G+A2)^2', '(G+A2/2)^2', '(G2+A2)^2/100', 'I']


def side_terms(NN):
    M = c.gram(NN); Mu = cp.miss(NN).astype(float); G = Mu @ Mu.T; A2 = (NN @ NN.T).astype(float)
    G2 = G @ G
    L = {'G': G, 'G2': G2, 'G3': G2 @ G, 'A2': A2, 'A2sq': A2 @ A2, 'GA2G': G @ A2 @ G, 'A2GA2': A2 @ G @ A2,
         '(G+A2)^2': (G + A2) @ (G + A2), '(G+A2/2)^2': (G + A2 / 2) @ (G + A2 / 2),
         '(G2+A2)^2/100': (G2 + A2) @ (G2 + A2) / 100, 'I': np.eye(36)}
    return np.array([np.sum(L[t] * M) for t in TERMS])


def features(state):
    N = c.adjacency(*state)
    return np.concatenate([side_terms(N), side_terms(N.T)])


def solve_lp(F):
    """max margin m s.t. F c <= -m (each core), sum c = 1, c >= 0."""
    n = F.shape[1]
    # variables: c (n), m (1); minimise -m
    A = np.hstack([F, np.ones((F.shape[0], 1))]); b = np.zeros(F.shape[0])
    Aeq = np.hstack([np.ones((1, n)), np.zeros((1, 1))]); beq = [1.0]
    res = linprog(np.r_[np.zeros(n), -1.0], A_ub=A, b_ub=b, A_eq=Aeq, b_eq=beq,
                  bounds=[(0, None)] * n + [(None, None)], method='highs')
    return res.x[:n], res.x[n]


def adversary(cvec, rng, steps):
    st = c.random_state(rng); g = lambda s: float(features(s) @ cvec)
    cur = g(st); best, bst = cur, st
    for t in range(steps):
        T = max(abs(cur), 1.0) * 0.3 * (0.001) ** (t / steps)
        rm, cm, bit = (x.copy() for x in st); mv = rng.integers(3)
        if mv == 0:
            k = rng.integers(12); j1, j2 = rng.choice(12, 2, replace=False); rm[k, j1], rm[k, j2] = rm[k, j2], rm[k, j1]
        elif mv == 1:
            j = rng.integers(12); k1, k2 = rng.choice(12, 2, replace=False); cm[k1, j], cm[k2, j] = cm[k2, j], cm[k1, j]
        else:
            k, j = rng.integers(12, size=2); bit[k, j] ^= 1
        new = (rm, cm, bit); v = g(new)
        if v >= cur or rng.random() < np.exp((v - cur) / T):
            st, cur = new, v
            if cur > best:
                best, bst = cur, new
    return best, bst


def main(rounds=8, steps=6000):
    rng = np.random.default_rng(7)
    pool = [c.random_state(rng) for _ in range(40)]
    F = np.array([features(s) for s in pool])
    for r in range(rounds):
        cvec, margin = solve_lp(F)
        best, bst = adversary(cvec, rng, steps)
        names = [f'P:{t}' for t in TERMS] + [f'Q:{t}' for t in TERMS]
        top = sorted([(w, nm) for w, nm in zip(cvec, names) if w > 1e-6], reverse=True)[:6]
        print(f'round {r}: LP margin on pool {margin:.3g}; adversary best value {best:.3g}; weights {[(nm, round(w, 4)) for w, nm in top]}', flush=True)
        if margin <= 1e-9:
            print('no certificate in this family separates the pool'); break
        F = np.vstack([F, features(bst)]); pool.append(bst)


if __name__ == '__main__':
    main(*[int(x) for x in sys.argv[1:]])
