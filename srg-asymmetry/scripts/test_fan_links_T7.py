"""Test every fan<->induced-count linking identity on T(7), a real (1,2)-geometry with 7 lines per point.
LHS: sum over vertices v and over the orbit O at v of A_P A_Q (fan side, from the adjacency of T(7)).
RHS: sum over completions c of (induced copies of T_c in T(7), counted with igraph LAD) * markings_c."""
import sys
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import numpy as np
import igraph as ig
import fan_sdp as fan, fan_link as fl
from twisted_geometry import build, parabola, graph_of

S = fan.fan_system(7, (sys.argv[1] if len(sys.argv) > 1 else None), verbose=False)
labels, pairs, Morb, pair_orbit = S['labels'], S['pairs'], S['Morb'], S['pair_orbit']
lid = {e: i for i, e in enumerate(labels)}
pid = {pr: i for i, pr in enumerate(pairs)}
pts, lines = build(7, parabola(7), ((2, 0), (0, 2)))
adj = graph_of(len(pts), lines)
nV = len(pts)
A = np.zeros((nV, nV), dtype=np.int8)
for u in range(nV):
    for w in adj[u]:
        A[u, w] = 1
G = ig.Graph.Adjacency(A.tolist(), mode='undirected')
# fan side: for each v, label the 84 distance-2 vertices and accumulate orbit sums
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
    Aloc = A[np.ix_(vert, vert)]                       # adjacency among the 84 labels
    Apair = np.array([Aloc[a, b] for a, b in pairs], dtype=float)
    np.add.at(msum, pair_orbit, Apair)
    prod = Apair[iu] * Apair[ju]
    np.add.at(ysum, Morb[iu, ju], prod)
# induced-subgraph side
items = [('m', o, [S['mreps'][o]]) for o in range(nm)]
for O, (i, j) in S['yreps'].items():
    items.append(('y', O, [pairs[i]] if i == j else [pairs[i], pairs[j]]))
worst = 0; tested = 0
for kind, o, groups in items:
    nvert, edges, free, marking = fl.configuration(labels, groups)
    if nvert > 8:
        continue
    rhs = 0
    for key, marks in fl.completions(nvert, edges, free, marking):
        H = ig.Graph(n=key[0], edges=list(key[1]))
        emb = G.count_subisomorphisms_vf2(H) if False else len(G.get_subisomorphisms_lad(H, induced=True))
        copies = emb // H.count_automorphisms(sh='fl')
        rhs += copies * marks
    lhs = msum[o] if kind == 'm' else ysum[o]
    tested += 1
    worst = max(worst, abs(lhs - rhs))
    flag = '' if abs(lhs - rhs) < 1e-6 else '   <-- MISMATCH'
    print(f'{kind} orbit {o:4d}: configuration {nvert} vertices, fan side {lhs:10.0f}, induced-count side {rhs:10.0f}{flag}', flush=True)
print(f'tested {tested} linking identities on T(7); worst absolute difference {worst}')
