"""Twin mu-sets in whole families: for every graph and vertex x, group the non-neighbours y of x by
S_x(y) = N(x) & N(y).  When some classes have size 2, let sigma_x swap the two members of each such class
and fix everything else; record whether sigma_x is an automorphism, split by whether the graph satisfies
the 4-vertex condition.  usage: twin_scan.py file.g6 [file.g6 ...]"""
import sys, os, collections, numpy as np, networkx as nx
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fourvc_scan import eps_matrix

def is4vc(A):
    E = eps_matrix(A); n = len(A); iu = np.triu_indices(n, 1); adj = A[iu] == 1
    return len(set(E[iu][adj].tolist())) == 1 and len(set(E[iu][~adj].tolist())) == 1

def main():
    for f in sys.argv[1:]:
        gs = [l.strip() for l in open(f) if l.strip() and not l.startswith('>')]
        stats = collections.Counter()
        for g in gs:
            A = nx.to_numpy_array(nx.from_graph6_bytes(g.encode()), dtype=np.int64); n = len(A)
            nb = [frozenset(np.nonzero(A[x])[0].tolist()) for x in range(n)]
            v4 = None
            for x in range(n):
                cls = collections.defaultdict(list)
                for y in range(n):
                    if y != x and not A[x, y]: cls[nb[x] & nb[y]].append(y)
                pairs = [c for c in cls.values() if len(c) == 2]
                if not pairs or any(len(c) > 2 for c in cls.values()): continue
                if v4 is None: v4 = is4vc(A)
                p = np.arange(n)
                for a, b in pairs: p[a], p[b] = b, a
                ok = np.array_equal(A[np.ix_(p, p)], A)
                full = len(pairs) * 2 == n - 1 - len(nb[x])
                stats[(('4VC' if v4 else 'not 4VC'), ('all classes pairs' if full else 'some pairs, rest singletons'), ('automorphism' if ok else 'NOT automorphism'))] += 1
        print(os.path.basename(f), len(gs), 'graphs:', dict(stats) if stats else 'no vertex with paired mu-sets', flush=True)

if __name__ == '__main__':
    main()
