"""The second subconstituent of a putative diamond-free srg(196,39,2,9), and the residual lattice as an eigenspace.

Cameron-Goethals-Seidel restricted eigenvalues: Delta(x) (the 156 non-neighbours of x, 30-regular) has eigenvalues
r = 3 (multiplicity >= f - k = 108), s = -10 (>= g - k = 9), and lambda - mu - theta for every non-principal
eigenvalue theta of Gamma(x) = 13 K3 (theta = 2 x12, theta = -1 x26), i.e. -9 x12 and -6 x26.  These add up to 156,
so the spectrum of Delta(x) is forced:  {30, 3^108, (-6)^26, (-9)^12, (-10)^9}.  The residual Gram is then
    M = 52 E_{-10}(Delta) = (1/40)(A - 30)(A - 3)(A + 6)(A + 9)          (A = adjacency of Delta(x)).
Checks: (1) the same statements on the real srg(243,22,1,2); (2) trace, edge and triangle counts of the 196 spectrum
(1092 triangles = 156 inner lines x 4 + 468 outer-line triangles).
Usage: python3 srg196_subconstituent.py
"""
from collections import Counter
import numpy as np
from hidden_dim_check import golay_parity_columns, cayley_f3


def main():
    cols = golay_parity_columns()
    A = cayley_f3(5, set(cols) | {tuple(2 * x % 3 for x in c) for c in cols})
    x = 0; Dx = [v for v in range(243) if v != x and not A[x, v]]
    ev, V = np.linalg.eigh(A[np.ix_(Dx, Dx)].astype(float))
    spec = sorted(Counter(np.round(ev, 6) + 0.0).items())
    print('243: spectrum of Delta(x)', spec, '(predicted 20, 4^110, (-5)^88, (-2)^10, 0^11)')
    evA, U = np.linalg.eigh(A.astype(float)); E = U[:, np.abs(evA + 5) < 1e-6]
    X = E / np.linalg.norm(E, axis=1, keepdims=True)
    W = X[list(np.nonzero(A[x])[0])]; Z = X[Dx] - X[Dx] @ (W.T @ np.linalg.solve(W @ W.T, W))
    G = Z @ Z.T; Pm = V[:, np.abs(ev + 5) < 1e-6]; P = Pm @ Pm.T
    print('243: residual Gram proportional to E_{-5}(Delta):', np.allclose(G, G[0, 0] / P[0, 0] * P))
    spec196 = {30: 1, 3: 108, -6: 26, -9: 12, -10: 9}
    print('196: multiplicities', sum(spec196.values()), '| trace', sum(t * m for t, m in spec196.items()),
          '| tr A^2', sum(t * t * m for t, m in spec196.items()), '= 156*30 =', 156 * 30,
          '| triangles', sum(t ** 3 * m for t, m in spec196.items()) // 6, '= 156*4 + 468 =', 156 * 4 + 468)


if __name__ == '__main__':
    main()
