"""Check the hidden dimensions of PQ_NONEXISTENCE.md / pq_tightness.py on graphs that exist.

For an eigenvalue theta of a strongly regular graph, restrict the eigenspace E_theta to the closed neighbourhood N[x]:
h_theta = mult(theta) - rank.  The formula of pq_tightness.py predicts
  Brouwer-Haemers srg(81,20,1,6) = Cay(F_3^4, vectors of an elliptic quadric):  (h_2, h_-7) = (40, 0);
  BvLS srg(243,22,1,2) = Cay(F_3^5, +- columns of a parity-check matrix of the ternary Golay code):  (110, 88).
Also prints, for the 99-graph parameters, the local numbers used in the notes: rank N = 14, dim ker N = 70,
and the hidden dimensions (40, 30) from the cosine formula.
Usage: python3 hidden_dim_check.py
"""
import itertools
from fractions import Fraction
import numpy as np


def cayley_f3(dim, conn):
    pts = list(itertools.product(range(3), repeat=dim)); idx = {p: i for i, p in enumerate(pts)}
    A = np.zeros((len(pts),) * 2, int)
    for p in pts:
        for c in conn:
            A[idx[p], idx[tuple((a + b) % 3 for a, b in zip(p, c))]] = 1
    return A


def hidden(A):
    ev, U = np.linalg.eigh(A.astype(float)); k = int(round(ev[-1]))
    Nx = [0] + list(np.nonzero(A[0])[0])
    out = []
    for th in sorted({int(round(x)) for x in ev}):
        if th == k:
            continue
        E = U[:, np.abs(ev - th) < 1e-6]
        rk = np.linalg.matrix_rank(E[Nx], tol=1e-8)
        out.append((th, E.shape[1], int(rk), E.shape[1] - int(rk)))
    return out


def golay_parity_columns():
    p = 3
    def divmod_poly(a, b):
        a = a[:]; q = [0] * (len(a) - len(b) + 1); inv = pow(b[-1], p - 2, p)
        for i in range(len(a) - len(b), -1, -1):
            c = a[i + len(b) - 1] * inv % p; q[i] = c
            for j, y in enumerate(b):
                a[i + j] = (a[i + j] - c * y) % p
        return q, a[:len(b) - 1]
    xn1 = [p - 1] + [0] * 10 + [1]
    g = next(list(c) + [1] for c in itertools.product(range(p), repeat=5)
             if c[0] and not any(divmod_poly(xn1, list(c) + [1])[1]))
    G = np.array([[0] * i + g + [0] * (11 - len(g) - i) for i in range(6)]) % p
    M = G.copy(); piv = []; r = 0
    for c in range(11):
        pr = next((i for i in range(r, 6) if M[i, c]), None)
        if pr is None:
            continue
        M[[r, pr]] = M[[pr, r]]; M[r] = M[r] * pow(int(M[r, c]), p - 2, p) % p
        for i in range(6):
            if i != r and M[i, c]:
                M[i] = (M[i] - M[i, c] * M[r]) % p
        piv.append(c); r += 1
    H = []
    for fcol in (c for c in range(11) if c not in piv):
        v = [0] * 11; v[fcol] = 1
        for i, pc in enumerate(piv):
            v[pc] = (-M[i, fcol]) % p
        H.append(v)
    H = np.array(H) % p
    assert not (G @ H.T % p).any()
    return [tuple(int(x) for x in H[:, j]) for j in range(11)]


def formula_hidden(v, k, s, t, theta, mult):
    u1 = Fraction(theta, k); u2 = -(1 + Fraction(theta)) / (v - k - 1)
    eig = [(1 - u1, (t + 1) * (s - 1)), (1 + (s - 1) * u1 - s * u2, t), (1 + (s - 1) * u1 + (k - s) * u2, 1)]
    return mult - (k - sum(m for e, m in eig if e == 0))


def main():
    q = lambda v: (v[0] * v[1] + v[2] ** 2 + v[3] ** 2) % 3
    A = cayley_f3(4, [v for v in itertools.product(range(3), repeat=4) if any(v) and q(v) == 0])
    print('Brouwer-Haemers (theta, mult, local rank, hidden):', hidden(A),
          '| formula:', formula_hidden(81, 20, 2, 9, 2, 60), formula_hidden(81, 20, 2, 9, -7, 20))
    cols = golay_parity_columns()
    A = cayley_f3(5, set(cols) | {tuple(2 * x % 3 for x in c) for c in cols})
    A2 = A @ A
    assert {int(A2[0, j]) for j in range(1, 243) if A[0, j]} == {1} and {int(A2[0, j]) for j in range(1, 243) if not A[0, j]} == {2}
    print('BvLS 243 (theta, mult, local rank, hidden):', hidden(A),
          '| formula:', formula_hidden(243, 22, 2, 10, 4, 132), formula_hidden(243, 22, 2, 10, -5, 110))
    # 99-graph local numbers: N is the 14 x 84 incidence of points of Gamma(x) and transversal pairs
    pts = range(14); line = lambda a: a // 2
    pairs = [(a, b) for a, b in itertools.combinations(pts, 2) if line(a) != line(b)]
    N = np.zeros((14, len(pairs)), int)
    for j, (a, b) in enumerate(pairs):
        N[a, j] = N[b, j] = 1
    rk = np.linalg.matrix_rank(N)
    print(f'99-graph: {len(pairs)} transversal pairs = non-neighbours; rank N = {rk}; dim ker N = {len(pairs) - rk}; '
          f'hidden (h_3, h_-4) = ({formula_hidden(99, 14, 2, 6, 3, 54)}, {formula_hidden(99, 14, 2, 6, -4, 44)}); '
          f'local group |Z2 wr S7| = {2 ** 7 * 5040}')


if __name__ == '__main__':
    main()
