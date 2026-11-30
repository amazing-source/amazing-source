"""Central involutions and twin mu-sets.
For a vertex x and y not adjacent to x let S_x(y) = N(x) & N(y) (the mu-set).  The automorphisms fixing
x and N(x) pointwise must permute each class {y : S_x(y) = S} (same mu-set).  If the classes all have
size 2 there is a canonical candidate sigma_x (swap the two members of every class); this is what
conjugation by a 3-transposition does in a Fischer space.
For each graph prints: the class sizes of mu-sets (over all x), whether sigma_x exists / is an
automorphism, the order of the pointwise stabiliser of {x} u N(x) in Aut, and for the involutions of
Aut whether they fix some closed neighbourhood pointwise.
usage: twin_mu.py file.g6 [indices...]   (1-based; default all)
"""
import sys, os, collections, numpy as np, networkx as nx
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fourvc_scan import generators
from invol_anatomy import closure

def analyse(A, label):
    n = len(A)
    nb = [frozenset(np.nonzero(A[x])[0].tolist()) for x in range(n)]
    sizes = collections.Counter(); sig_ok = 0; sig_def = 0
    for x in range(n):
        cls = collections.defaultdict(list)
        for y in range(n):
            if y != x and not A[x, y]:
                cls[nb[x] & nb[y]].append(y)
        sz = collections.Counter(len(v) for v in cls.values())
        sizes[tuple(sorted(sz.items()))] += 1
        if set(sz) == {2}:
            sig_def += 1
            p = list(range(n))
            for v in cls.values(): p[v[0]], p[v[1]] = v[1], v[0]
            P = np.array(p)
            if np.array_equal(A[np.ix_(P, P)], A): sig_ok += 1
    gens = generators(A)
    G = closure(gens, n) if gens else {tuple(range(n))}
    idt = tuple(range(n))
    # pointwise stabiliser of closed neighbourhoods
    cstab = collections.Counter()
    for x in range(n):
        F = [x] + sorted(nb[x])
        cstab[sum(1 for g in G if all(g[v] == v for v in F))] += 1
    inv = [g for g in G if g != idt and all(g[g[i]] == i for i in range(n))]
    central = 0
    for g in inv:
        fix = {i for i in range(n) if g[i] == i}
        if any(x in fix and nb[x] <= fix for x in fix): central += 1
    print(f'{label}: n={n} |Aut|={len(G)} involutions={len(inv)} central(fix a closed nbhd)={central} '
          f'| pointwise stab of closed nbhds {dict(cstab)} | mu-class sizes {dict(sizes)} '
          f'| sigma_x defined at {sig_def} vertices, automorphism at {sig_ok}', flush=True)

def main():
    f = sys.argv[1]
    gs = [l.strip() for l in open(f) if l.strip()]
    idxs = list(map(int, sys.argv[2:])) or list(range(1, len(gs) + 1))
    for i in idxs:
        A = nx.to_numpy_array(nx.from_graph6_bytes(gs[i - 1].encode()), dtype=np.int64)
        analyse(A, f'{os.path.basename(f)}#{i}')

if __name__ == '__main__':
    main()
