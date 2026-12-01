"""Second test bed for the linking identities: the vertex-transitive (1,2)-geometry T(5) x H(2,3)
(675 vertices, 7 lines per point; flat along the H(2,3) directions, twisted along T(5)).
Induced counts by LAD with one pattern vertex pinned to a fixed vertex v0:
   z_T = n * sum_i #emb(pattern vertex i -> v0) / (|Aut T| * |T|)."""
import sys, itertools
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import numpy as np
import igraph as ig
import fan_sdp as fan, fan_link as fl
from twisted_geometry import build, parabola, graph_of

S = fan.fan_system(7, (sys.argv[1] if len(sys.argv) > 1 else None), verbose=False)
labels, pairs, Morb, pair_orbit = S['labels'], S['pairs'], S['Morb'], S['pair_orbit']
pts5, lines5 = build(5, parabola(5), ((1, 0), (0, 1)))
adj5 = graph_of(len(pts5), lines5)
V9 = [(i, j) for i in range(3) for j in range(3)]
adj9 = [set(b for b, w in enumerate(V9) if w != u and (w[0] == u[0] or w[1] == u[1])) for u in V9]
n5, n9 = len(pts5), 9
nV = n5 * n9
def vid(a, b): return a * n9 + b
adj = [set() for _ in range(nV)]
for a in range(n5):
    for b in range(n9):
        for a2 in adj5[a]: adj[vid(a, b)].add(vid(a2, b))
        for b2 in adj9[b]: adj[vid(a, b)].add(vid(a, b2))
A = np.zeros((nV, nV), dtype=np.int8)
for u in range(nV):
    for w in adj[u]: A[u, w] = 1
G = ig.Graph.Adjacency(A.tolist(), mode='undirected')
assert all(len(adj[u]) == 14 for u in range(nV))
nm, ny = S['nm'], S['ny']
msum = np.zeros(nm); ysum = np.zeros(ny)
iu, ju = np.triu_indices(len(pairs))
for v in range(nV):
    nb = sorted(adj[v]); seen = set(); lines_v = []
    for x in nb:
        if x in seen: continue
        y = next(w for w in adj[x] if w in adj[v] and w != v)
        lines_v.append((x, y)); seen |= {x, y}
    point_of = {}
    for li, (x, y) in enumerate(lines_v):
        point_of[2 * li] = x; point_of[2 * li + 1] = y
    vert = []
    for (p, q) in labels:
        cn = set(adj[point_of[p]]) & set(adj[point_of[q]]) - {v}
        assert len(cn) == 1
        vert.append(cn.pop())
    vert = np.array(vert)
    Aloc = A[np.ix_(vert, vert)]
    Apair = np.array([Aloc[a, b] for a, b in pairs], dtype=float)
    np.add.at(msum, pair_orbit, Apair)
    np.add.at(ysum, Morb[iu, ju], Apair[iu] * Apair[ju])
v0 = 0
def induced_count(key):
    m = key[0]
    H = ig.Graph(n=m, edges=list(key[1]))
    tot = 0
    for i in range(m):
        domains = [list(range(nV))] * m
        domains = [[v0] if j == i else list(range(nV)) for j in range(m)]
        tot += len(G.get_subisomorphisms_lad(H, domains=domains, induced=True))
    return nV * tot / (H.count_automorphisms(sh='fl') * m)
items = [('m', o, [S['mreps'][o]]) for o in range(nm)]
for O, (i, j) in S['yreps'].items():
    items.append(('y', O, [pairs[i]] if i == j else [pairs[i], pairs[j]]))
worst = 0; tested = 0; nonzero = 0
for kind, o, groups in items:
    nvert, edges, free, marking = fl.configuration(labels, groups)
    if nvert > 8:
        continue
    comps = list(fl.completions(nvert, edges, free, marking))
    rhs = sum(induced_count(key) * marks for key, marks in comps)
    lhs = msum[o] if kind == 'm' else ysum[o]
    tested += 1; nonzero += lhs > 0
    worst = max(worst, abs(lhs - rhs))
    flag = '' if abs(lhs - rhs) < 1e-6 else '   <-- MISMATCH'
    print(f'{kind} orbit {o:4d}: {nvert} vertices, {len(comps)} completion(s), fan side {lhs:10.0f}, induced-count side {rhs:12.2f}{flag}', flush=True)
print(f'T(5) x H(2,3): tested {tested} linking identities ({nonzero} with nonzero counts); worst absolute difference {worst}')
