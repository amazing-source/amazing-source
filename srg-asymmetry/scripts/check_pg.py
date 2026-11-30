"""The partial geometry identity  t(s - alpha + 1) Q = alpha (t + 1) (E - P)  on two proper partial geometries.
For pg(s,t,alpha):  C(lam,2) - eps_edge = t(alpha-1)(s-alpha+1) + E - P,   eps_nonedge = (t+1)alpha(alpha-1) + Q,
E = t(alpha-1)(t(alpha-1) - 2 alpha + 3)/2.  Prints P, Q read off from the 4-vertex constants."""
import itertools, numpy as np, networkx as nx, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fourvc_scan import eps_matrix

def consts(A):
    E = eps_matrix(A); n = len(A); iu = np.triu_indices(n, 1); adj = A[iu] == 1
    return sorted(set(E[iu][adj].tolist())), sorted(set(E[iu][~adj].tolist()))

def srg(A):
    n = len(A); k = int(A[0].sum()); A2 = A @ A
    return n, k, sorted(set(A2[A == 1].tolist())), sorted(set(A2[(A == 0) & ~np.eye(n, dtype=bool)].tolist()))

def report(name, A, s, t, al):
    n, k, lam, mu = srg(A); lam = lam[0]; mu = mu[0]
    assert (k, lam, mu) == (s * (t + 1), s - 1 + t * (al - 1), al * (t + 1)), (k, lam, mu)
    ea, eb = consts(A)
    E = t * (al - 1) * (t * (al - 1) - 2 * al + 3) // 2
    out = []
    for a in ea:
        P = a - (lam * (lam - 1) // 2 - t * (al - 1) * (s - al + 1) - E)
        out.append(P)
    Qs = [b - (t + 1) * al * (al - 1) for b in eb]
    print(f'{name}: SRG({n},{k},{lam},{mu}) = pg({s},{t},{al}); eps on edges {ea}, on non-edges {eb}; '
          f'E = {E}, P = {out}, Q = {Qs}; identity t(s-a+1)Q = a(t+1)(E-P): '
          f'{[t*(s-al+1)*Q == al*(t+1)*(E-P) for P, Q in zip(out, Qs)] if len(out)==1 and len(Qs)==1 else "not 4VC"}')

# van Lint-Schrijver pg(5,5,2): sum-zero vectors of F_3^6 modulo the all-one vector, Cayley graph on {e_i - e_j}
pts = [v for v in itertools.product(range(3), repeat=6) if v[0] == 0 and sum(v) % 3 == 0]
idx = {v: i for i, v in enumerate(pts)}
def norm(v):
    v = [x % 3 for x in v]; c = v[0]; return tuple((x - c) % 3 for x in v)
S = set()
for i in range(6):
    for j in range(6):
        if i != j:
            d = [0] * 6; d[i] += 1; d[j] -= 1; S.add(norm(d))
A = np.zeros((81, 81), np.int64)
for v in pts:
    for d in S:
        w = norm([a + b for a, b in zip(v, d)]); A[idx[v], idx[w]] = 1
report('van Lint-Schrijver', A, 5, 5, 2)

# Haemers pg(4,17,2): edges of the Hoffman-Singleton graph, adjacent when disjoint and joined by an edge
H = nx.hoffman_singleton_graph(); edges = [tuple(sorted(e)) for e in H.edges()]
eid = {e: i for i, e in enumerate(edges)}
B = np.zeros((175, 175), np.int64)
for (a, b) in edges:
    for u, w in ((a, b), (b, a)):
        for x in H[u]:
            if x == w: continue
            for y in H[x]:
                if y == u: continue
                f = tuple(sorted((x, y)))
                if a not in f and b not in f: B[eid[(a, b)], eid[f]] = 1
report('Haemers (Hoffman-Singleton edges)', B, 4, 17, 2)
