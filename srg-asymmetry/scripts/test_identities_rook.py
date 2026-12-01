"""Check every local-counting identity of orders <= 9 (local_counting.equations) on the actual srg(9,4,1,2),
the 3x3 rook graph, using its true induced densities.  Any failure would mean a wrong identity."""
import itertools
from fractions import Fraction
from math import comb
import local_counting as lc
V = [(i, j) for i in range(3) for j in range(3)]
adj = [sum(1 << b for b, w in enumerate(V) if w != v and (w[0] == v[0] or w[1] == v[1])) for v in V]
n, k, N = 9, 4, 2
M = 9
types, ext = lc.build_types(M)
y = {}
for m in range(1, M + 1):
    for key in types[m]:
        y[key] = Fraction(0)
    for S in itertools.combinations(range(9), m):
        sub = [sum(1 << b for b, x in enumerate(S) if (adj[u] >> x) & 1) for u in S]
        y[lc.canon(sub, m)[0]] += 1
    for key in types[m]:
        y[key] /= comb(n, m)
rows = lc.equations(types, ext, n, k, M)
bad = sum(1 for row in rows if sum(c * y[key] for key, c in row.items()) != 0)
print(f'{len(rows)} identities of orders <= {M} checked on the 3x3 rook graph: {bad} fail')
