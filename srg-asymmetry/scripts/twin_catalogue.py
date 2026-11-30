"""All-pairs twin vertices across catalogue families (numpy version of twin_scan.py).
For each graph: vertices whose non-neighbours pair up by equal mu-sets; whether sigma_x is an
automorphism; rank of the distinct mu-sets; whether the graph has the 4-vertex condition."""
import sys, os, collections, numpy as np, networkx as nx
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fourvc_scan import eps_matrix
def is4vc(A):
    E = eps_matrix(A.astype(np.int64)); n = len(A); iu = np.triu_indices(n, 1); adj = A[iu] == 1
    return len(set(E[iu][adj].tolist())) == 1 and len(set(E[iu][~adj].tolist())) == 1
for f in sys.argv[1:]:
    stats = collections.Counter(); graphs_with = 0; total = 0
    for l in open(f):
        g = l.strip()
        if not g: continue
        total += 1
        A = nx.to_numpy_array(nx.from_graph6_bytes(g.encode()), dtype=np.uint8); n = len(A)
        found = False
        for x in range(n):
            nb = np.nonzero(A[x])[0]; non = np.nonzero(A[x] == 0)[0]; non = non[non != x]
            M = A[np.ix_(non, nb)]
            keys = [M[i].tobytes() for i in range(len(non))]
            cnt = collections.Counter(keys)
            if set(cnt.values()) != {2}: continue
            found = True
            cls = collections.defaultdict(list)
            for i, k_ in enumerate(keys): cls[k_].append(non[i])
            p = np.arange(n)
            for a, b in cls.values(): p[a], p[b] = b, a
            ok = np.array_equal(A[np.ix_(p, p)], A)
            reps = np.array([M[keys.index(k_)] for k_ in cls], dtype=float)
            full = np.linalg.matrix_rank(reps) == len(cls)
            stats[(ok, full)] += 1
        if found:
            graphs_with += 1
            stats[('graph is 4VC', is4vc(A))] += 1
    print(f'{os.path.basename(f)}: {total} graphs, {graphs_with} with an all-pairs vertex; '
          f'(sigma automorphism, mu-sets independent) counts: {dict(stats)}', flush=True)
