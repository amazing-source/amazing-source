"""Extension property: is G_loc = Aut(Gamma)_x * Sw_x at every vertex?
G_loc = automorphisms of the local structure (graph on N(x) + family of mu-sets);
Sw_x  = permutations of the non-neighbours preserving every mu-set class (prod of Sym(class sizes));
Aut_x = stabiliser of x;  Aut_x cap Sw_x = pointwise stabiliser of {x} u N(x).
The property holds iff |G_loc| = |Aut_x| |Sw_x| / |Aut_x cap Sw_x|.
usage: extension_test.py file.g6 [indices]"""
import sys, collections, math, numpy as np, networkx as nx
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from local_vs_global import dread, local_order

def orders(A, x):
    n = len(A); edges = [set(np.nonzero(A[i, i + 1:])[0] + i + 1) for i in range(n)]
    G = list(np.nonzero(A[x])[0]); rest = [v for v in range(n) if v != x and v not in G]
    st = dread(edges, n, [[x], [v for v in range(n) if v != x]])
    pw = dread(edges, n, [[x]] + [[g] for g in G] + [rest])
    cls = collections.Counter(A[G, y].tobytes() for y in rest)
    sw = math.prod(math.factorial(c) for c in cls.values())
    return local_order(A, x), st, sw, pw

gs = [l.strip() for l in open(sys.argv[1]) if l.strip()]
for i in (list(map(int, sys.argv[2:])) or range(1, len(gs) + 1)):
    A = nx.to_numpy_array(nx.from_graph6_bytes(gs[i - 1].encode()), dtype=np.int64)
    res = collections.Counter()
    for M, tag in ((A, ''), (1 - A - np.eye(len(A), dtype=np.int64), 'complement ')):
        for x in range(len(M)):
            lo, st, sw, pw = orders(M, x)
            res[(tag + ('holds' if lo * pw == st * sw else f'FAILS local={lo} stab={st} Sw={sw} pw={pw}'))] += 1
    print(f'{sys.argv[1]}#{i}: {dict(res)}', flush=True)
