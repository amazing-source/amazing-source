"""CODE99.md Section 7 (observation): joint residual Gram rank of the two stars X_x, X_x' on one line through v.
z_w.z_w' = S_ww' - P(w,w'); the stars are joined by a perfect matching phi (mu-skeleton (c)).  Reports the H(7,3)
ball and the minimum found by simulated annealing over (star matchings, phi).  Not exhaustive.
Usage: python3 code99_two_star_rank.py [seed] [restarts]"""
import random, sys
import numpy as np
from code99_mech import p, pval, rank_mod

OTHER = [(j, b) for j in range(1, 7) for b in range(2)]
V = [frozenset({(0, 0), q}) for q in OTHER] + [frozenset({(0, 1), q}) for q in OTHER]
P0 = np.array([[pval(V[i], V[j]) for j in range(24)] for i in range(24)], dtype=np.int64)


def joint_rank(Mx, Mb, phi):
    A = np.zeros((24, 24), dtype=np.int64)
    for a, b in Mx:
        A[a, b] = A[b, a] = 1
    for a, b in Mb:
        A[12 + a, 12 + b] = A[12 + b, 12 + a] = 1
    for i in range(12):
        A[i, 12 + phi[i]] = A[12 + phi[i], i] = 1
    G = (1 - 2 * A - P0) % p
    np.fill_diagonal(G, 5)
    return rank_mod(G)


if __name__ == '__main__':
    sid = {q: k for k, q in enumerate(OTHER)}
    ham = [(sid[(j, 0)], sid[(j, 1)]) for j in range(1, 7)]
    print('H(7,3) ball (Hamming stars, phi = same label point):', joint_rank(ham, ham, list(range(12))))
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 3)
    def rand_matching():
        idx = list(range(12)); rng.shuffle(idx)
        return [(idx[2 * k], idx[2 * k + 1]) for k in range(6)]
    best = 99
    for restart in range(int(sys.argv[2]) if len(sys.argv) > 2 else 30):
        Mx, Mb = rand_matching(), rand_matching()
        phi = list(range(12)); rng.shuffle(phi)
        cur, T = joint_rank(Mx, Mb, phi), 1.0
        for step in range(3000):
            kind = rng.randrange(3)
            nMx, nMb, nphi = list(Mx), list(Mb), list(phi)
            if kind == 0:
                i, j = rng.sample(range(12), 2); nphi[i], nphi[j] = nphi[j], nphi[i]
            else:
                M = nMx if kind == 1 else nMb
                a, b = rng.sample(range(6), 2); (p1, q1), (p2, q2) = M[a], M[b]
                M[a], M[b] = ((p1, p2), (q1, q2)) if rng.random() < 0.5 else ((p1, q2), (q1, p2))
            r = joint_rank(nMx, nMb, nphi)
            if r <= cur or rng.random() < np.exp((cur - r) / T):
                Mx, Mb, phi, cur = nMx, nMb, nphi, r
                best = min(best, cur)
            T = max(0.05, T * 0.999)
    print('lowest joint rank found by annealing:', best)
