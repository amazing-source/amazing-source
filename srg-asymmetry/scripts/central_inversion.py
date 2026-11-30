"""SYMMETRY99.md §3 and §5.

Part 1: is the central inversion at a vertex (fix v, swap the two points of every line through v) an automorphism?
  Fast test: prescribe the antipodal map on N[v] and extend layer by layer (a vertex at distance d >= 2 is the
  unique common neighbour of the images of its neighbours at distance d-1), then check every edge.
  Run on H(3,3), the dodecahedral (1,2)-geometry (every vertex), and T(7), T(13), T(19).
Part 2 (--pair [seconds]): in a 99-graph, must the two stars on a line through v be mirror images?
  CP-SAT on the exact constraints involving only N[v], the two stars and the 60 other vertices at distance 2
  (both mu-skeletons, the matching between the stars, and the exact common-neighbour counts across the stars).
Usage: python3 central_inversion.py [--pair seconds]
"""
import itertools, sys
from collections import deque
import networkx as nx
from twisted_geometry import build, parabola
from code99_mech import star_matching


def central_inversion_is_aut(adj, v):
    n = len(adj)
    dist = {v: 0}; dq = deque([v]); order = []
    while dq:
        u = dq.popleft(); order.append(u)
        for w in adj[u]:
            if w not in dist:
                dist[w] = dist[u] + 1; dq.append(w)
    phi = {v: v}
    for x in adj[v]:
        phi[x] = next(w for w in adj[x] if w in adj[v] and w != v)
    for u in order:
        if dist[u] < 2:
            continue
        back = [w for w in adj[u] if dist[w] == dist[u] - 1]
        cand = set.intersection(*[set(adj[phi[w]]) for w in back]) - set(phi.values())
        cand = {c for c in cand if dist.get(c) == dist[u]}
        if len(cand) != 1:
            return False
        phi[u] = cand.pop()
    return all({phi[w] for w in adj[u]} == set(adj[phi[u]]) for u in range(n))


def adj_of(G):
    nodes = list(G.nodes()); ix = {u: i for i, u in enumerate(nodes)}
    return [set(ix[w] for w in G[u]) for u in nodes]


def part1():
    H = nx.Graph()
    for a in itertools.product(range(3), repeat=3):
        for i in range(3):
            for t in (1, 2):
                b = list(a); b[i] = (b[i] + t) % 3; H.add_edge(a, tuple(b))
    adj = adj_of(H)
    print('H(3,3): central inversion at every vertex:', all(central_inversion_is_aut(adj, v) for v in range(len(adj))))
    D = nx.dodecahedral_graph(); dist = dict(nx.all_pairs_shortest_path_length(D))
    G = nx.Graph([(u, w) for u in D for w in D if u < w and dist[u][w] == 2])
    adj = adj_of(G)
    print('dodecahedral geometry: central inversion at every vertex:',
          all(central_inversion_is_aut(adj, v) for v in range(len(adj))))
    for q in (7, 13, 19):
        w = next(a for a in range(2, q) if pow(a, 3, q) == 1)
        pts, lines = build(q, parabola(q), ((w, 0), (0, w)))
        adj = [set() for _ in pts]
        for L in lines:
            a, b, c = tuple(L)
            for x, y in ((a, b), (b, c), (a, c)):
                adj[x].add(y); adj[y].add(x)
        print(f'T({q}) (vertex-transitive): central inversion at a vertex:', central_inversion_is_aut(adj, 0), flush=True)


STAR = [(j, b) for j in range(1, 7) for b in range(2)]
SID = {s: i for i, s in enumerate(STAR)}


def pair_model(Mx, Mxb, timeout=900):
    from ortools.sat.python import cp_model
    m = cp_model.CpModel()
    matched_x = {frozenset((SID[a], SID[b])) for a, b in Mx}
    matched_b = {frozenset((SID[a], SID[b])) for a, b in Mxb}
    px, pb = {}, {}
    for a, b in Mx:
        px[SID[a]] = SID[b]; px[SID[b]] = SID[a]
    for a, b in Mxb:
        pb[SID[a]] = SID[b]; pb[SID[b]] = SID[a]
    nonm_x = [k for k in itertools.combinations(range(12), 2) if frozenset(k) not in matched_x]
    nonm_b = [k for k in itertools.combinations(range(12), 2) if frozenset(k) not in matched_b]
    Op = [(P, Q) for P, Q in itertools.combinations(STAR, 2) if P[0] != Q[0]]
    f = {(u, k): m.NewBoolVar('') for u in range(60) for k in range(60)}
    g = {(u, k): m.NewBoolVar('') for u in range(60) for k in range(60)}
    phi = {(s, t): m.NewBoolVar('') for s in range(12) for t in range(12)}
    for u in range(60):
        m.AddExactlyOne([f[u, k] for k in range(60)]); m.AddExactlyOne([g[u, k] for k in range(60)])
    for k in range(60):
        m.AddExactlyOne([f[u, k] for u in range(60)]); m.AddExactlyOne([g[u, k] for u in range(60)])
    for s in range(12):
        m.AddExactlyOne([phi[s, t] for t in range(12)]); m.AddExactlyOne([phi[t, s] for t in range(12)])
    Ax = {(u, s): sum(f[u, k] for k, pr in enumerate(nonm_x) if s in pr) for u in range(60) for s in range(12)}
    Ab = {(u, t): sum(g[u, k] for k, pr in enumerate(nonm_b) if t in pr) for u in range(60) for t in range(12)}
    for star_matched, Aadj, phimap in ((matched_x, Ax, lambda s, t: phi[s, t]), (matched_b, Ab, lambda s, t: phi[t, s])):
        for s, P in enumerate(STAR):
            m.Add(sum([Aadj[u, s] for u, (A, B) in enumerate(Op) if P in (A, B)] + [phimap(s, SID[P])]) == 1)
            for y in STAR:
                if y == P:
                    continue
                ybar = (y[0], 1 - y[1]); w = SID[y]
                target = 2 - (1 if P == ybar else 0) - (1 if frozenset((s, w)) in star_matched else 0)
                m.Add(sum([Aadj[u, s] for u, (A, B) in enumerate(Op) if y in (A, B)] + [phimap(s, SID[y])]) == target)
    bx = {(u, s): m.NewBoolVar('') for u in range(60) for s in range(12)}
    bb = {(u, t): m.NewBoolVar('') for u in range(60) for t in range(12)}
    for u in range(60):
        for s in range(12):
            m.Add(bx[u, s] == Ax[u, s]); m.Add(bb[u, s] == Ab[u, s])
    for s in range(12):
        for t in range(12):
            shared = 1 if STAR[s] == STAR[t] else 0
            terms = []
            for u in range(60):
                z = m.NewBoolVar(''); m.AddBoolAnd([bx[u, s], bb[u, t]]).OnlyEnforceIf(z)
                m.AddBoolOr([bx[u, s].Not(), bb[u, t].Not()]).OnlyEnforceIf(z.Not()); terms.append(z)
            lhs = shared + phi[px[s], t] + phi[s, pb[t]] + sum(terms)
            m.Add(lhs == 1).OnlyEnforceIf(phi[s, t]); m.Add(lhs == 2).OnlyEnforceIf(phi[s, t].Not())
    sol = cp_model.CpSolver(); sol.parameters.max_time_in_seconds = timeout; sol.parameters.num_workers = 4
    return sol.StatusName(sol.Solve(m))


def mirror(M):
    return [((a[0], 1 - a[1]), (b[0], 1 - b[1])) for a, b in M]


if __name__ == '__main__':
    if '--pair' in sys.argv:
        t = float(sys.argv[sys.argv.index('--pair') + 1]) if len(sys.argv) > sys.argv.index('--pair') + 1 else 900
        for tx, ty in [((1,) * 6, (3, 3)), ((1,) * 6, 'mirror'), ((3, 3), 'mirror'), ((3, 3), (1,) * 6),
                       ((2, 2, 2), 'mirror'), ((2, 2, 2), (1,) * 6)]:
            Mx = star_matching(tx)
            My = mirror(Mx) if ty == 'mirror' else star_matching(ty)
            print(tx, '|', ty, '|', pair_model(Mx, My, t), flush=True)
    else:
        part1()
