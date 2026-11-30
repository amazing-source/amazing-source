"""At each vertex: rank of the linear system (zero-diagonal + type-3 equations) on Sym(ker N), and whether the
extension property holds.  usage: linear_vs_extension.py file.g6 indices"""
import sys, itertools, collections, math, numpy as np, networkx as nx
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from extension_test import orders

def linrank(A, x):
    G = np.nonzero(A[x])[0]; D = np.nonzero(A[x] == 0)[0]; D = D[D != x]
    N = A[np.ix_(G, D)].astype(float)
    _, S, Vt = np.linalg.svd(N); rk = int((S > 1e-9).sum()); K = Vt[rk:].T; d = K.shape[1]
    if d == 0: return 0, 0
    iu = np.triu_indices(d); rows = []
    for j in range(len(D)): v = K[j]; rows.append(np.outer(v, v)[iu])            # Pi_K e_y in K-coordinates
    for a, b in itertools.combinations(range(len(G)), 2):
        v = K.T @ (N[a] * N[b]); rows.append(np.outer(v, v)[iu])
    return d, np.linalg.matrix_rank(np.array(rows), tol=1e-7)

gs = [l.strip() for l in open(sys.argv[1]) if l.strip()]
for i in map(int, sys.argv[2:]):
    A = nx.to_numpy_array(nx.from_graph6_bytes(gs[i - 1].encode()), dtype=np.int64)
    res = collections.Counter()
    for x in range(len(A)):
        d, rk = linrank(A, x); lo, st, sw, pw = orders(A, x)
        res[(f'linear system {"FULL" if rk == d*(d+1)//2 else "deficient"}', 'extends' if lo * pw == st * sw else 'obstructed')] += 1
    print(f'{sys.argv[1]}#{i}:', dict(res), flush=True)
