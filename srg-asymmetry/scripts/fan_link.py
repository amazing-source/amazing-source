"""Linking equations between fan-SDP moments and induced-subgraph counts (orders <= M).

A fan variable (first moment of a label pair P, or second moment of label pairs P, Q) averages A_P (or
A_P A_Q) over the vertex v and over the frame group.  Summed over v and over the orbit at v, it counts rooted
configurations: v, the points in the labels, and the distance-2 vertices, with the prescribed adjacencies.
Summing over the unprescribed adjacencies among those distance-2 vertices gives
    99 |O| y_O = sum_c z(T_c) * (number of markings of (v, {P, Q}) in T_c),
whenever the configuration has at most M vertices.
"""
import itertools
import igraph as ig
import local_counting as lc


def configuration(labels, groups):
    """groups: list of tuples of distance-2 labels that must be pairwise adjacent within each group (P or Q).
    Returns (vertex count, fixed edge list, list of free pairs, marking) in a local numbering."""
    dlabels = sorted({e for g in groups for e in g})
    pts = sorted({p for e in dlabels for p in labels[e]})
    vid = {'v': 0}
    for p in pts:
        vid[('p', p)] = len(vid)
    for e in dlabels:
        vid[('d', e)] = len(vid)
    edges = set()
    for p in pts:
        edges.add((0, vid[('p', p)]))
        if (p ^ 1) in pts and p < (p ^ 1):
            edges.add((vid[('p', p)], vid[('p', p ^ 1)]))
    for e in dlabels:
        for p in labels[e]:
            edges.add(tuple(sorted((vid[('p', p)], vid[('d', e)]))))
    fixed_adj = set()
    for g in groups:
        a, b = g
        fixed_adj.add(tuple(sorted((vid[('d', a)], vid[('d', b)]))))
    dv = [vid[('d', e)] for e in dlabels]
    free = [tuple(sorted(pq)) for pq in itertools.combinations(dv, 2) if tuple(sorted(pq)) not in fixed_adj]
    marking = (0, frozenset(frozenset((vid[('d', a)], vid[('d', b)])) for a, b in groups))
    return len(vid), sorted(edges | fixed_adj), free, marking


def completions(nvert, edges, free, marking):
    """Yield (canonical type key, number of markings in the type) for every locally valid completion."""
    for bits in itertools.product((0, 1), repeat=len(free)):
        E = list(edges) + [pq for pq, bt in zip(free, bits) if bt]
        adj = [0] * nvert
        for i, j in E:
            adj[i] |= 1 << j; adj[j] |= 1 << i
        ok = True
        for i in range(nvert):
            for j in range(i + 1, nvert):
                cn = bin(adj[i] & adj[j]).count('1')
                if (adj[i] >> j) & 1:
                    if cn > 1: ok = False; break
                elif cn > 2: ok = False; break
            if not ok: break
        if not ok:
            continue
        key, g = lc.canon(adj, nvert)
        # markings: images of (v, {P, Q}) under Aut(g)
        imgs = set()
        for aut in g.get_automorphisms_vf2():
            v0 = aut[marking[0]]
            groups = frozenset(frozenset(aut[x] for x in pq) for pq in marking[1])
            imgs.add((v0, groups))
        yield key, len(imgs)
