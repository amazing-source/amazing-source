"""THREE_AND_SEVEN.md, section 5: the triangle-and-square complex of (1,2)-geometries.

K(G) is the 2-complex with the vertices and edges of G, a 2-cell on every triangle (line) and a 2-cell on every
4-cycle (in a (1,2)-geometry every 4-cycle joins two vertices at distance 2 through their two common
neighbours). The universal cover of K(G) is again a (1,2)-geometry with the same number of lines per point.

For each geometry this script prints dim H_1(K; F_p) for p = 2, 3, 5, 7 and for the prime 32749. If that last
dimension is 0, then H_1(K; Q) = 0 as well, because the rank over Q is at least the rank mod p.
Cohomology classes are represented by cocycles that vanish on a BFS spanning tree, so
dim H_1(K; F_p) = (number of non-tree edges) - rank_p(2-cell equations on the non-tree edges).

Controls:
- H(2,3), H(3,3) and H(4,3) are simply connected, so H_1 = 0;
- BvLS = H(11,3)/(ternary Golay code), so pi_1 = Z_3^6 and H_1(F_3) has dimension 6. The script also builds
  the Z_3^6 cover from the six F_3 cocycles and checks that it is distance-regular with the intersection array
  of H(11,3) (which characterises H(11,3), Egawa 1981).

Run: python3 -I scripts/three_seven_homology.py [edge files of srg(243,22,1,2) graphs ...]
"""
import os
import sys
from collections import deque

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from three_seven_243 import bvls, is_srg_243, load                  # noqa: E402
from three_seven_layers import T, hamming, is_12                     # noqa: E402

PRIMES = (2, 3, 5, 7, 32749)


def complex_data(adj):
    n = len(adj)
    N = [set(a) for a in adj]
    edges = sorted((u, w) for u in range(n) for w in adj[u] if u < w)
    eid = {e: i for i, e in enumerate(edges)}

    def oe(a, b):                                    # oriented edge a -> b as (index, sign)
        return (eid[(a, b)], 1) if a < b else (eid[(b, a)], -1)

    cells = []
    for (a, b) in edges:
        for c in N[a] & N[b]:
            if c > b:
                cells.append([oe(a, b), oe(b, c), oe(c, a)])
    for x in range(n):
        far = set().union(*[N[y] for y in N[x]]) - N[x] - {x}
        for z in far:
            y, w = sorted(N[x] & N[z])
            if x < z and x < y:                 # each 4-cycle once: from the diagonal holding its least vertex
                cells.append([oe(x, y), oe(y, z), oe(z, w), oe(w, x)])
    tree, seen, Q = set(), {0}, deque([0])
    while Q:
        u = Q.popleft()
        for w in adj[u]:
            if w not in seen:
                seen.add(w)
                tree.add(eid[(min(u, w), max(u, w))])
                Q.append(w)
    assert len(seen) == n
    free = [i for i in range(len(edges)) if i not in tree]
    col = {e: j for j, e in enumerate(free)}
    eqs = [[(col[e], s) for e, s in c if e in col] for c in cells]
    complex_data.cells = cells                       # full boundaries, for spread_cocycle
    return edges, free, eqs


def rref_rows(M, p):
    """Row-reduce M (float array with integer entries mod p) in place; return (R, pivots)."""
    rows, cols = M.shape
    r, piv = 0, []
    for c in range(cols):
        if r == rows:
            break
        nz = np.flatnonzero(M[r:, c])
        if nz.size == 0:
            continue
        i = r + nz[0]
        if i != r:
            M[[r, i]] = M[[i, r]]
        M[r] = np.mod(M[r] * pow(int(M[r, c]), p - 2, p), p)
        colv = M[:, c].copy()
        colv[r] = 0
        nzr = np.flatnonzero(colv)
        if nzr.size:
            M[nzr] = np.mod(M[nzr] - np.outer(colv[nzr], M[r]), p)
        piv.append(c)
        r += 1
    return M[:r], piv


def rank_mod_p(eqs, ncols, p, batch=512, want_basis=False):
    B = np.zeros((0, ncols))
    piv = []
    for s in range(0, len(eqs), batch):
        chunk = eqs[s:s + batch]
        M = np.zeros((len(chunk), ncols))
        for i, eq in enumerate(chunk):
            for j, sg in eq:
                M[i, j] += sg
        M = np.mod(M, p)
        if piv:
            M = np.mod(M - np.mod(M[:, piv], p) @ B, p)
        M = M[np.any(M != 0, axis=1)]
        if M.shape[0] == 0:
            continue
        R, newpiv = rref_rows(M, p)
        if B.shape[0]:
            B = np.mod(B - B[:, newpiv] @ R, p)
        B = np.vstack([B, R])
        piv += newpiv
        if len(piv) == ncols:
            break
    if not want_basis:
        return len(piv)
    freecols = [c for c in range(ncols) if c not in set(piv)]
    null = []
    for fc in freecols:
        v = np.zeros(ncols, dtype=np.int64)
        v[fc] = 1
        v[piv] = np.mod(-B[:, fc], p).astype(np.int64)
        null.append(v)
    return len(piv), null


def h1_dims(adj):
    edges, free, eqs = complex_data(adj)
    return {p: len(free) - rank_mod_p(eqs, len(free), p) for p in PRIMES}, (edges, free, eqs)


def propagate(free, eqs):
    """Certificate of simple connectivity. In the presentation of pi_1 (generators: non-tree edges; relators:
    2-cell boundaries; every edge occurs at most once in a boundary), a relator all of whose edges but one are
    already known to be trivial forces that edge to be trivial. Returns the number of edges never forced;
    0 proves pi_1(K) = 1."""
    n = len(free)
    known = np.zeros(n, bool)
    cols = [sorted({j for j, _ in eq}) for eq in eqs]
    inc = [[] for _ in range(n)]
    for ci, cs in enumerate(cols):
        for j in cs:
            inc[j].append(ci)
    cnt = [len(cs) for cs in cols]
    Q = deque(ci for ci in range(len(eqs)) if cnt[ci] == 1)
    while Q:
        ci = Q.popleft()
        if cnt[ci] != 1:
            continue
        j = next(j for j in cols[ci] if not known[j])
        known[j] = True
        for cj in inc[j]:
            cnt[cj] -= 1
            if cnt[cj] == 1:
                Q.append(cj)
    return int((~known).sum())


def abelian_cover(adj, edges, free, cocycles, p=3):
    """Cover with deck group F_p^r from r cocycles on the non-tree edges; vertex (u, a) -> u * p^r + a."""
    r = len(cocycles)
    size = p ** r
    val = {}
    for j, e in enumerate(free):
        val[edges[e]] = np.array([c[j] for c in cocycles]) % p
    pw = p ** np.arange(r)
    digits = np.array([(a // pw) % p for a in range(size)])           # size x r
    nadj = []
    for u in range(len(adj)):
        row = []
        for w in adj[u]:
            e = (min(u, w), max(u, w))
            shift = val.get(e, np.zeros(r, dtype=np.int64))
            if u > w:
                shift = (-shift) % p
            row.append(w * size + ((digits + shift) % p) @ pw)
        nadj.append(np.stack(row, axis=1))                             # size x deg
    out = np.zeros((len(adj) * size, len(adj[0])), dtype=np.int64)
    for u in range(len(adj)):
        out[u * size:(u + 1) * size] = nadj[u]
    return out


def bfs_dist(nbr, src):
    d = np.full(nbr.shape[0], -1, dtype=np.int64)
    d[src] = 0
    front = np.array([src])
    k = 0
    while front.size:
        k += 1
        cand = np.unique(nbr[front].ravel())
        cand = cand[d[cand] < 0]
        d[cand] = k
        front = cand
    return d


def check_hamming_cover(nbr, m, sources):
    """Distance-regular around each source with the intersection array of H(m,3)?"""
    from math import comb
    for s in sources:
        d = bfs_dist(nbr, s)
        if d.min() < 0 or d.max() != m:
            return False
        if any(int((d == i).sum()) != comb(m, i) * 2 ** i for i in range(m + 1)):
            return False
        dn = d[nbr]                                                     # n x deg
        di = d[:, None]
        c = (dn == di - 1).sum(1)
        a = (dn == di).sum(1)
        if not (np.array_equal(c, d) and np.array_equal(a, d)):
            return False
    return True


def dodecahedral():
    import networkx as nx
    G = nx.dodecahedral_graph()
    D = dict(nx.all_pairs_shortest_path_length(G))
    return [sorted(w for w in G if D[u][w] == 2) for u in sorted(G)]


def adj_of(A):
    return [list(np.flatnonzero(r)) for r in A]


def reroot(adj, root):
    """Relabel the vertices so that root becomes 0 (complex_data grows its BFS tree from vertex 0)."""
    perm = list(range(len(adj)))
    perm[0], perm[root] = root, 0
    return [[perm[w] for w in adj[perm[i]]] for i in range(len(adj))]


def certify(adj, data=None, tries=8):
    """Run the propagation from BFS trees at several roots; 0 left proves pi_1 = 1."""
    best = None
    roots = [0] + [int(r) for r in np.random.default_rng(1).integers(0, len(adj), tries - 1)]
    for root in roots:
        _, free, eqs = data if (root == 0 and data) else complex_data(reroot(adj, root))
        left = propagate(free, eqs)
        best = left if best is None else min(best, left)
        if left == 0:
            break
    return best, len(free)


def show(name, adj, indent=""):
    dims, data = h1_dims(adj)
    if any(dims.values()):                                          # H_1 != 0 already rules out pi_1 = 1
        pi1 = "pi_1 != 1"
    else:                                                           # H_1 = 0: propagation may still stall
        pi1 = "pi_1 = 1 (certified)" if certify(adj, data)[0] == 0 else "pi_1 undetermined (perfect, propagation stalled)"
    print(f"{indent}{name:34s} (1,2)-geometry: {is_12(adj)}  n={len(adj):6d}  N={len(adj[0]) // 2:2d}  "
          f"dim H1(K;F_p), p=2,3,5,7,32749: {[dims[p] for p in PRIMES]}  {pi1}", flush=True)
    return dims, data


def spread_cocycle(A, adj):
    """Proposition 5.3, checked on one graph. Find a regular spread; relabel the points of each spread line by
    Z_3 so that the matchings between adjacent spread lines become translations x -> x + a (if possible); put
    h = 0 on spread edges and h = a on matching edges; check that h vanishes on every 2-cell of K and is not a
    coboundary, which proves H^1(K; F_3) != 0 by an explicit class."""
    from three_seven_243 import equitable_partition
    n = len(adj)
    N = [set(a) for a in adj]
    lines = sorted({tuple(sorted((x, a, *(N[x] & N[a])))) for x in range(n) for a in adj[x]})
    spread = equitable_partition(A, [list(l) for l in lines], {0, 3})
    if spread is None:
        return "no regular spread"
    lid = {x: i for i, l in enumerate(spread) for x in l}
    raw = {x: l.index(x) for l in spread for x in l}
    nb = {i: {} for i in range(len(spread))}                     # nb[i][j] = matching line i -> line j
    for x in range(n):
        for y in adj[x]:
            if lid[y] != lid[x]:
                nb[lid[x]].setdefault(lid[y], {})[x] = y
    sign = {0: 1}
    lab = lambda x: (sign[lid[x]] * raw[x]) % 3
    Q = deque([0])
    while Q:                                                     # gauge: make every tree matching even
        i = Q.popleft()
        for j, phi in nb[i].items():
            if j not in sign:
                sign[j] = 1
                perm = [None] * 3
                for x, y in phi.items():
                    perm[lab(x)] = lab(y)
                if len({(perm[t] - t) % 3 for t in range(3)}) != 1:   # odd: flip line j
                    sign[j] = -1
                Q.append(j)
    a = {}
    for i in nb:
        for j, phi in nb[i].items():
            shifts = {(lab(y) - lab(x)) % 3 for x, y in phi.items()}
            if len(shifts) != 1:
                return "regular spread whose matchings cannot all be made translations (an S_3-cover)"
            a[(i, j)] = shifts.pop()
    edges, _, _ = complex_data(adj)
    h = np.array([0 if lid[u] == lid[w] else a[(lid[u], lid[w])] for (u, w) in edges])
    cocycle = all(sum(s * int(h[e]) for e, s in c) % 3 == 0 for c in complex_data.cells)
    phi = {0: 0}
    Q = deque([0])
    eid = {e: i for i, e in enumerate(edges)}
    hv = lambda u, w: int(h[eid[(u, w)]]) if u < w else -int(h[eid[(w, u)]])
    while Q:
        u = Q.popleft()
        for w in adj[u]:
            if w not in phi:
                phi[w] = (phi[u] + hv(u, w)) % 3
                Q.append(w)
    coboundary = all((phi[w] - phi[u] - hv(u, w)) % 3 == 0 for (u, w) in edges)
    return (f"regular spread, matchings are translations after relabelling; spread cocycle vanishes on all "
            f"{len(complex_data.cells)} 2-cells: {cocycle}; is a coboundary: {coboundary}"
            f"{'  => H^1(K;F_3) != 0' if cocycle and not coboundary else ''}")


def layers(nbr, src=0):
    d = bfs_dist(nbr, src)
    return [int((d == i).sum()) for i in range(d.max() + 1)]


def covers(name, adj, dims, data):
    """Build the connected Z_3^r cover given by the r = dim H1(K;F_3) cocycles and describe it."""
    edges, free, eqs = data
    r = dims[3]
    if r == 0:
        return
    _, null = rank_mod_p(eqs, len(free), 3, want_basis=True)
    assert len(null) == r
    nbr = abelian_cover(adj, edges, free, null, 3)
    m = len(adj[0]) // 2
    print(f"   {name}: Z_3^{r} cover, {nbr.shape[0]} vertices, layers from one vertex {layers(nbr)}", flush=True)
    if nbr.shape[0] == 3 ** m:
        ok = check_hamming_cover(nbr, m, sources=[u * 3 ** r for u in range(len(adj))])
        print(f"   {name}: distance-regular with the intersection array of H({m},3) around one vertex of every "
              f"fibre: {ok}{'  => the cover is H(%d,3) (Egawa)' % m if ok else ''}", flush=True)
    elif nbr.shape[0] <= 5000:
        cadj = [list(map(int, row)) for row in nbr]
        left, nfree = certify(cadj)
        verdict = (f"pi_1 = 1 (certified), so pi_1 = Z_3^{r} and this cover is the universal cover"
                   if left == 0 else f"propagation stalls ({left} of {nfree} edges left)")
        print(f"   {name}: the cover is a (1,2)-geometry: {is_12(cadj)}; {verdict}", flush=True)


def spread_removed(A, adj):
    """Proposition 5.4: G' = G minus the edges of a regular spread. Is it a (1,2)-geometry with N - 1 lines
    per point, and is it simply connected?"""
    from three_seven_243 import equitable_partition
    n = len(adj)
    N = [set(a) for a in adj]
    lines = sorted({tuple(sorted((x, a, *(N[x] & N[a])))) for x in range(n) for a in adj[x]})
    spread = equitable_partition(A, [list(l) for l in lines], {0, 3})
    if spread is None:
        return None
    lid = {x: i for i, l in enumerate(spread) for x in l}
    gadj = [[w for w in adj[x] if lid[w] != lid[x]] for x in range(n)]
    d = bfs_dist(np.array(gadj), 0)
    left, nfree = certify(gadj)
    return (f"G minus its spread edges: (1,2)-geometry with {len(gadj[0]) // 2} lines per point: {is_12(gadj)}; "
            f"layers {[int((d == i).sum()) for i in range(d.max() + 1)]}; "
            + ("pi_1 = 1 (certified)" if left == 0 else f"propagation stalls ({left} of {nfree})"))


if __name__ == "__main__":
    for name, adj in [("H(2,3)", hamming(2)), ("H(3,3)", hamming(3)), ("H(4,3)", hamming(4)),
                      ("dodecahedral (N=3, diameter 3)", dodecahedral()),
                      ("T(5)", T(5)), ("T(7) = G147", T(7))]:
        show(name, adj)
    A = bvls()
    adj = adj_of(A)
    dims, data = show("BvLS", adj)
    assert dims[3] == 6 and all(dims[p] == 0 for p in PRIMES if p != 3)          # positive control
    print(f"   BvLS: {spread_cocycle(A, adj)}", flush=True)
    covers("BvLS", adj, dims, data)
    for path in sys.argv[1:]:
        A = load(path)
        assert is_srg_243(A)
        adj = adj_of(A)
        name = os.path.basename(path)
        dims, data = show(name, adj)
        print(f"   {name}: {spread_cocycle(A, adj)}", flush=True)
        if dims[3]:
            print(f"   {name}: {spread_removed(A, adj)}", flush=True)
        covers(name, adj, dims, data)
