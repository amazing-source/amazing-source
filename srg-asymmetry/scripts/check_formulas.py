"""Check the 4-vertex constants of two geometric families against the formulas of FOUR_VERTEX.md:
lines of PG(3,3) (Steiner graph, m = 4) and the bilinear forms graph H_3(2,h) (net, m = 4)."""
import itertools, numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fourvc_scan import eps_matrix

def consts(A):
    E = eps_matrix(A); n = len(A); iu = np.triu_indices(n, 1); adj = A[iu] == 1
    return sorted(set(E[iu][adj].tolist())), sorted(set(E[iu][~adj].tolist()))

q = 3
# points of PG(3,3): normalised nonzero vectors
pts = [v for v in itertools.product(range(q), repeat=4) if any(v) and v[next(i for i in range(4) if v[i])] == 1]
idx = {p: i for i, p in enumerate(pts)}
def norm(v):
    v = [x % q for x in v]; i = next(j for j in range(4) if v[j]); inv = pow(v[i], q - 2, q)
    return tuple(x * inv % q for x in v)
lines = set()
for a, b in itertools.combinations(pts, 2):
    L = frozenset(norm([s * x + t * y for x, y in zip(a, b)]) for s in range(q) for t in range(q) if (s, t) != (0, 0))
    lines.add(L)
lines = list(lines); b = len(lines)
A = np.zeros((b, b), np.int64)
for i, j in itertools.combinations(range(b), 2):
    if lines[i] & lines[j]: A[i, j] = A[j, i] = 1
m, r = q + 1, (len(pts) - 1) // q
lam = r - 2 + (m - 1) ** 2; Ep = (m - 1) ** 2 * (m - 2) ** 2 // 2
print('PG(3,3) lines:', b, 'vertices; computed (alpha, beta) =', consts(A),
      '; formula with P = E\'_m, Q = 0:', lam * (lam - 1) // 2 - (m - 1) ** 2 * (r - m), m * m * (m - 1))

for h in (2, 3):
    N = q ** h
    pts2 = list(itertools.product(range(q), repeat=2 * h))   # (first row, second row)
    n = len(pts2); idx2 = {p: i for i, p in enumerate(pts2)}
    A = np.zeros((n, n), np.int64)
    for i, p in enumerate(pts2):
        for j in range(i + 1, n):
            d = [(x - y) % q for x, y in zip(p, pts2[j])]
            r1, r2 = d[:h], d[h:]
            # rank 1 iff rows are dependent (one is a multiple of the other)
            rank1 = (not any(r1)) or (not any(r2)) or any(all((c * a - b2) % q == 0 for a, b2 in zip(r1, r2)) for c in range(1, q))
            if rank1: A[i, j] = A[j, i] = 1
    m = q + 1; lam = N - 2 + (m - 1) * (m - 2); Em = (m - 1) * (m - 2) * (m * m - 5 * m + 7) // 2
    print(f'H_3(2,{h}): n={n}, k={A[0].sum()}; computed (alpha,beta) =', consts(A),
          '; formula with P = E_m, Q = 0:', lam * (lam - 1) // 2 - (m - 1) * (m - 2) * (N - m + 1), m * (m - 1) * (m - 2))
