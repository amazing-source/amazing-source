"""Independent checks for statements in the report (each check can fail)."""
import sys, os, itertools, numpy as np
from math import isqrt
sys.path.insert(0, os.path.dirname(__file__))
from graphs import coset_graph_F3, golay_parity_check, srg_params, load_edges, lines
import igraph as ig

# 1. Regular spread of BvLS (cosets of one direction) -> quotient is SRG(81,20,1,6), eigenvalues shifted by -2
H = golay_parity_check(); A = coset_graph_F3(H)
pts = list(itertools.product(range(3), repeat=5)); idx = {p: i for i, p in enumerate(pts)}
h = tuple(H[:, 0] % 3)
cls = {}
for p in pts:
    rep = min(tuple((np.array(p) + c * np.array(h)) % 3) for c in range(3)); cls.setdefault(rep, []).append(idx[p])
S = list(cls.values()); m = len(S)
Q = np.zeros((m, m), dtype=np.int64); ok_regular = True
for i, Si in enumerate(S):
    for j, Sj in enumerate(S):
        if i != j:
            e = int(A[np.ix_(Si, Sj)].sum()); ok_regular &= e in (0, 3); Q[i, j] = 1 if e == 3 else 0
print('1. BvLS direction spread regular:', ok_regular, ' quotient params:', srg_params(Q),
      ' eigenvalues:', sorted(set(np.round(np.linalg.eigvalsh(Q.astype(float))).astype(int))))

# 2. Abelian Cayley theorem (every prime dividing v divides Delta) on controls, and the failure case it excludes
def cayley(group_orders, conn):
    els = list(itertools.product(*[range(o) for o in group_orders])); id_ = {e: i for i, e in enumerate(els)}
    M = np.zeros((len(els),) * 2, dtype=np.int64)
    for e in els:
        for s in conn:
            M[id_[e], id_[tuple((a + b) % o for a, b, o in zip(e, s, group_orders))]] = 1
    return M
lattice6 = cayley((6, 6), [(a, 0) for a in range(1, 6)] + [(0, a) for a in range(1, 6)])
shrikhande = cayley((4, 4), [(1, 0), (3, 0), (0, 1), (0, 3), (1, 1), (3, 3)])
octa = cayley((6,), [(1,), (2,), (4,), (5,)])
for name, M in [('K6xK6 on Z6^2', lattice6), ('Shrikhande on Z4^2', shrikhande), ('octahedron K_{3x2} on Z6 (imprimitive)', octa)]:
    p = srg_params(M); v, k, l, mu = p; D = isqrt((l - mu) ** 2 + 4 * (k - mu))
    from sympy import factorint
    print(f'2. {name}: {p} Delta={D} primes(v)={list(factorint(v))} all divide Delta: {all(D % q == 0 for q in factorint(v))}')

# 3. 2n^2+1 = 3^m: (3^m-1)/2 a square only for m = 1, 2, 5 (m <= 3000); and 7 | n never occurs
sols = [m for m in range(1, 3001) if isqrt((3**m - 1) // 2) ** 2 == (3**m - 1) // 2]
print('3. m <= 3000 with (3^m-1)/2 a square:', sols, ' n =', [isqrt((3**m - 1)//2) for m in sols])
print('   order of 3 mod 7 =', next(e for e in range(1, 7) if pow(3, e, 7) == 1))

# 4. Spectral-gap identity: the five sets satisfy t = T_{(Delta-1)/2} (lines per point minus one) and v = 2n^2+1
for D in (3, 7, 9, 21, 63):
    k = (D * D + 7) // 4; n = k // 2; v = (k * k + 2) // 2
    print(f'4. Delta={D:2d}: n={n} t=n-1={n-1} = T_{(D-1)//2}={(D-1)//2*((D-1)//2+1)//2}  v={v}=2n^2+1={2*n*n+1}  7|n:{n%7==0}')
