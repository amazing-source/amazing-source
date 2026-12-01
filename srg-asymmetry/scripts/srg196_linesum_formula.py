"""Residual line sums of a diamond-free srg(196,39,2,9) as class functions  (PQ_NONEXISTENCE.md §8.1, item 6).

For a line K not through x with U-set U = K u F(K) (|U| = 52), R_K = (2/sqrt 13) pi_x(chi_U), where pi_x projects onto
the (-10)-eigenvectors vanishing on N[x].  Since P_-10 chi_U = chi_U - 13/49 and <P chi_U, P e_v> = chi_U(v) - 13/49,
    <R_K, R_K'> = (4/13) [ |U cap U'| - 676/49 - c_U^T G^+ c_U' ],   G = P_-10 on N[x] = (3I - A)/13 + 9/637 J.
This script evaluates the pseudo-inverse term exactly on N[x] = x + 13 triangles and checks the closed form
    <R_K, R_K'> = (4/13)|U cap U'| + 13 - 13(X + X') + 9XX' - sum_j a_j a'_j - |U cap U' cap N(x)|
(X = [x in U], a_j = |U cap L_j|) on random traces obeying 10X + sum_j a_j = 13 (true for every U-set), and prints
the norms of the four line types (balanced outer 3, unbalanced outer 1, inner {0,3^12} 0, inner {2^3,3^10} 6).
Usage: python3 srg196_linesum_formula.py
"""
import numpy as np


def setup():
    n = 40
    A = np.zeros((n, n)); A[0, 1:] = A[1:, 0] = 1
    for j in range(13):
        t = range(1 + 3 * j, 4 + 3 * j)
        for a in t:
            for b in t:
                if a != b:
                    A[a, b] = 1
    G = (3 * np.eye(n) - A) / 13 + 9 / 637 * np.ones((n, n))
    return np.linalg.pinv(G)


def exact(Gp, t1, t2, inter):
    return 4 / 13 * (inter - 676 / 49 - (t1 - 13 / 49) @ Gp @ (t2 - 13 / 49))


def closed(t1, t2, inter):
    a1 = t1[1:].reshape(13, 3).sum(1); a2 = t2[1:].reshape(13, 3).sum(1)
    return 4 / 13 * inter + 13 - 13 * (t1[0] + t2[0]) + 9 * t1[0] * t2[0] - a1 @ a2 - t1[1:] @ t2[1:]


def main():
    Gp = setup(); rng = np.random.default_rng(0)
    def rand_trace():
        t = np.zeros(40)
        if rng.random() < 0.5:
            t[0] = 1; t[1 + rng.choice(39, 3, replace=False)] = 1
        else:
            t[1 + rng.choice(39, 13, replace=False)] = 1
        return t
    err = max(abs(exact(Gp, t1, t2, i) - closed(t1, t2, i))
              for t1, t2, i in ((rand_trace(), rand_trace(), rng.choice([0, 13, 26, 52])) for _ in range(2000)))
    print(f'closed form vs pseudo-inverse: max error {err:.1e} over 2000 random trace pairs')
    tri = lambda j, i: 1 + 3 * j + i
    def tr(pts):
        t = np.zeros(40); t[list(pts)] = 1; return t
    types = {'balanced outer': tr([tri(j, 0) for j in range(13)]),
             'unbalanced outer': tr([tri(0, 0), tri(1, 0), tri(1, 1)] + [tri(j, 0) for j in range(3, 13)]),
             'inner {0,3^12}': tr([0, tri(5, 0), tri(5, 1), tri(5, 2)]),
             'inner {2^3,3^10}': tr([0, tri(0, 0), tri(1, 0), tri(2, 0)])}
    for name, t in types.items():
        print(f'{name:18s} |R|^2 = {closed(t, t, 52):.0f}  (pseudo-inverse: {exact(Gp, t, t, 52):.6f})')


if __name__ == '__main__':
    main()
