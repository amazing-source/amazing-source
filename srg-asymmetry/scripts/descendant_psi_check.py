"""Check: for a descendant Delta_v of a regular two-graph (srg with k = 2*mu), with v adjoined as an
isolated vertex and S the Seidel matrix, eps(x,y) + Psi(x,y,v)/64 depends only on adjacency, where
Psi(x,y,v) = u^T S u, u = S_x o S_y o S_v.  Also report whether the graph satisfies 4VC."""
import sys, numpy as np, networkx as nx
def load(path):
    return [nx.to_numpy_array(nx.from_graph6_bytes(l.strip().encode()), dtype=np.int64)
            for l in open(path) if l.strip()]
def check(A):
    n = len(A); Ae = np.zeros((n + 1, n + 1), dtype=np.int64); Ae[:n, :n] = A
    S = 1 - np.eye(n + 1, dtype=np.int64) - 2 * Ae; v = n
    vals = {0: set(), 1: set()}; eps = {0: set(), 1: set()}; psis = {0: set(), 1: set()}
    for x in range(n):
        for y in range(x + 1, n):
            c = np.nonzero(A[x] & A[y])[0]
            e = int(A[np.ix_(c, c)].sum() // 2)
            u = S[x] * S[y] * S[v]
            psi = int(u @ S @ u)
            a = int(A[x, y])
            vals[a].add(e + psi / 64); eps[a].add(e); psis[a].add(psi)
    return vals, eps, psis
for path in sys.argv[1:]:
    graphs = load(path)
    bad = 0; fourvc = []
    for i, A in enumerate(graphs):
        n = len(A); k = int(A[0].sum())
        vals, eps, psis = check(A)
        if len(vals[0]) != 1 or len(vals[1]) != 1: bad += 1
        if len(eps[0]) == 1 and len(eps[1]) == 1: fourvc.append(i + 1)
    print(f'{path.split("/")[-1]}: {len(graphs)} graphs (n={n}, k={k}); identity eps + Psi/64 = const(adjacency) fails for {bad}; 4VC graphs: {fourvc}')
