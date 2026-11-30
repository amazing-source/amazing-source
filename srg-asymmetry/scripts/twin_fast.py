"""Fast twin-mu-set reflection test (numpy): for each graph and vertex x, classes of non-neighbours by
mu-set; if some classes are pairs (and none larger), sigma_x swaps them; test automorphism.
usage: twin_fast.py file(.g6|.csv.gz)"""
import sys, gzip, csv, collections, numpy as np, networkx as nx

def graphs(path):
    if path.endswith('.csv.gz'):
        for r in csv.DictReader(gzip.open(path, 'rt')): yield r['g6'], int(r['aut'])
    else:
        for l in open(path):
            if l.strip(): yield l.strip(), None

stats = collections.Counter(); per = collections.Counter()
for g, aut in graphs(sys.argv[1]):
    A = nx.to_numpy_array(nx.from_graph6_bytes(g.encode()), dtype=np.uint8); n = len(A)
    defined = ok = 0
    for x in range(n):
        nbx = A[x].astype(bool)
        non = np.nonzero(~nbx)[0]; non = non[non != x]
        sig = np.packbits(A[np.ix_(non, np.nonzero(nbx)[0])], axis=1)
        cls = collections.defaultdict(list)
        for i, y in enumerate(non): cls[sig[i].tobytes()].append(y)
        sizes = collections.Counter(len(c) for c in cls.values())
        if 2 not in sizes or max(sizes) > 2: continue
        p = np.arange(n)
        for c in cls.values():
            if len(c) == 2: p[c[0]], p[c[1]] = c[1], c[0]
        defined += 1; good = np.array_equal(A[np.ix_(p, p)], A); ok += good
        stats[('all pairs' if set(sizes) == {2} else 'pairs + singletons', good)] += 1
    per[(defined > 0, ok == defined)] += 1
print(sys.argv[1], dict(stats), '| graphs with some sigma_x defined / all of them automorphisms:', dict(per))
