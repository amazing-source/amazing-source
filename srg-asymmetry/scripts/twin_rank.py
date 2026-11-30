"""For vertices whose non-neighbours pair up by equal mu-sets: rank (over Q) of the distinct mu-set
vectors in R^{N(x)} versus the number of pairs.  Full rank => sigma_x is an automorphism by the twin
lemma (FOUR_VERTEX.md Lemma 8).  usage: twin_rank.py file(.g6|.csv.gz) [maxgraphs]"""
import sys, gzip, csv, collections, numpy as np, networkx as nx
def graphs(path):
    if path.endswith('.csv.gz'):
        for r in csv.DictReader(gzip.open(path, 'rt')): yield r['g6']
    else:
        for l in open(path):
            if l.strip(): yield l.strip()
mx = int(sys.argv[2]) if len(sys.argv) > 2 else 10**9
res = collections.Counter()
for gi, g in enumerate(graphs(sys.argv[1])):
    if gi >= mx: break
    A = nx.to_numpy_array(nx.from_graph6_bytes(g.encode()), dtype=np.uint8); n = len(A)
    for x in range(n):
        nbx = np.nonzero(A[x])[0]; non = np.nonzero(A[x] == 0)[0]; non = non[non != x]
        M = A[np.ix_(non, nbx)]
        cls = collections.defaultdict(list)
        for i in range(len(non)): cls[M[i].tobytes()].append(i)
        if set(len(c) for c in cls.values()) != {2}: continue
        reps = np.array([M[c[0]] for c in cls.values()], dtype=float)
        rk = np.linalg.matrix_rank(reps)
        res[(len(cls), rk)] += 1
print(sys.argv[1], 'all-pairs vertices: (number of pairs, rank of distinct mu-sets) ->', dict(res))
