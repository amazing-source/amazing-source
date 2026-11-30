"""Berlekamp-van Lint-Seidel graph = coset graph of the ternary Golay code; its code at the free prime 3."""
import itertools, numpy as np
p = 3
def polymul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): r[i + j] = (r[i + j] + x * y) % p
    return r
g = [p - 1, 0, 1, p - 1, 1, 1]          # -1 + x^2 - x^3 + x^4 + x^5 (low to high)
h1 = [p - 1, p - 1, 1, p - 1, 0, 1]      # -1 - x + x^2 - x^3 + x^5
prod = polymul(polymul(g, h1), [p - 1, 1])   # times (x - 1)
print('x^11 - 1 factorization check:', prod == [p - 1] + [0] * 10 + [1])
n = 11
G = np.array([[(g + [0] * n)[(j - i) % n] if 0 <= (j - i) % n < len(g) else 0 for j in range(n)] for i in range(6)]) % p
G = np.array([[g[(j - i)] if 0 <= j - i < len(g) else 0 for j in range(n)] for i in range(6)]) % p
def rank_mod(M, p):
    M = [list(map(lambda x: int(x) % p, r)) for r in M]; rk = 0
    for c in range(len(M[0])):
        pv = next((i for i in range(rk, len(M)) if M[i][c]), None)
        if pv is None: continue
        M[rk], M[pv] = M[pv], M[rk]; inv = pow(M[rk][c], -1, p); M[rk] = [(x * inv) % p for x in M[rk]]
        for i in range(len(M)):
            if i != rk and M[i][c]:
                f = M[i][c]; M[i] = [(a - f * b) % p for a, b in zip(M[i], M[rk])]
        rk += 1
    return rk
print('Golay generator rank:', rank_mod(G.tolist(), p))
# dual (parity check) by brute force nullspace
Hrows = []
for v in itertools.product(range(p), repeat=n):
    v = np.array(v)
    if not ((G @ v) % p).any() and v.any():
        if rank_mod(Hrows + [v.tolist()], p) > len(Hrows): Hrows.append(v.tolist())
    if len(Hrows) == 5: break
H = np.array(Hrows) % p
cols = [tuple(H[:, i]) for i in range(n)]
conn = set(cols) | {tuple((-np.array(c)) % p) for c in cols}
V = list(itertools.product(range(p), repeat=5)); idx = {v: i for i, v in enumerate(V)}
A = np.zeros((243, 243), dtype=np.int64)
for v in V:
    for c in conn:
        A[idx[v], idx[tuple((np.array(v) + np.array(c)) % p)]] = 1
k = A.sum(axis=1); A2 = A @ A
lam = {int(A2[i, j]) for i in range(243) for j in range(243) if A[i, j]}
mu = {int(A2[i, j]) for i in range(243) for j in range(243) if i != j and not A[i, j]}
print('BvLS:', set(k.tolist()), 'lambda', lam, 'mu', mu)
r1 = rank_mod((A - np.eye(243, dtype=np.int64)).tolist(), 3)
S = (np.ones((243, 243), dtype=np.int64) - np.eye(243, dtype=np.int64) - 2 * A) % 3
print('rank_3(A - I) =', r1, '; rank_3(Seidel) =', rank_mod(S.tolist(), 3), '; S^2 mod 3 zero:', not ((S @ S) % 3).any())
# generalized Reed-Muller dimensions over F_3 in 5 variables, degree <= rho (exponents <= 2)
dims = {rho: sum(1 for e in itertools.product(range(3), repeat=5) if sum(e) <= rho) for rho in range(11)}
print('GRM(rho, 5) dimensions over F_3:', dims)
