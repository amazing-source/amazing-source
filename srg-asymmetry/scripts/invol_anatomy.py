"""Anatomy of the automorphisms of given graphs: group elements (by closure of dreadnaut generators),
the involutions, their fixed-point sets and the subgraph induced on the fixed points, and the orbits.
usage: invol_anatomy.py file.g6 i1 i2 ...   (1-based indices)
"""
import sys, os, numpy as np, networkx as nx, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fourvc_scan import generators, eps_matrix

def closure(gens, n, limit=200000):
    idt = tuple(range(n)); seen = {idt}; frontier = [idt]
    gens = [tuple(g) for g in gens]
    while frontier and len(seen) < limit:
        new = []
        for h in frontier:
            for g in gens:
                c = tuple(g[h[i]] for i in range(n))
                if c not in seen: seen.add(c); new.append(c)
        frontier = new
    return seen

def main():
    f = sys.argv[1]; idxs = list(map(int, sys.argv[2:]))
    gs = [l.strip() for l in open(f) if l.strip()]
    for i in idxs:
        A = nx.to_numpy_array(nx.from_graph6_bytes(gs[i - 1].encode()), dtype=np.int64); n = len(A)
        G = closure(generators(A), n)
        orders = collections.Counter()
        inv = []
        for g in G:
            k, h = 1, g
            while h != tuple(range(n)):
                h = tuple(g[h[j]] for j in range(n)); k += 1
            orders[k] += 1
            if k == 2: inv.append(g)
        # orbits
        parent = list(range(n))
        def find(a):
            while parent[a] != a: parent[a] = parent[parent[a]]; a = parent[a]
            return a
        for g in G:
            for x in range(n): parent[find(x)] = find(g[x])
        orb = collections.Counter(find(x) for x in range(n))
        print(f'graph #{i}: |G|={len(G)} element orders {dict(sorted(orders.items()))} vertex orbit sizes {sorted(orb.values())}')
        types = collections.Counter()
        for g in inv:
            fix = [x for x in range(n) if g[x] == x]
            sub = A[np.ix_(fix, fix)]
            deg = sorted(collections.Counter(sub.sum(1).tolist()).items()) if fix else []
            # does g map each vertex to a neighbour, a non-neighbour?
            mv = [x for x in range(n) if g[x] != x]
            adjmoved = sum(int(A[x, g[x]]) for x in mv) // 2
            types[(len(fix), str(deg), adjmoved)] += 1
        for (nf, deg, am), c in sorted(types.items()):
            print(f'   {c} involutions with {nf} fixed points (fixed subgraph degrees {deg}), {am} of the swapped pairs adjacent')

if __name__ == '__main__':
    main()
