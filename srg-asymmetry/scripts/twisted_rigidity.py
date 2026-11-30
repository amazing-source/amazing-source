"""SYMMETRY99.md §1-§2: the family T(q), every twist, and the rigidity of its completion.

T_s(q): points (m,k), m in F_q^2, k in Z_3; lines {(m,0), (m+n,1), (m+(1+s)n,2)}, n in P = {(t,t^2)}, s != 0, -1.

Parts (python3 twisted_rigidity.py [part ...]; default: all):
  twists      every s for q = 3, 5, 7, 11, 13: (1,2)-check, |Aut|, vertex orbits, isomorphism classes (needs igraph)
  inversion   the explicit quadratic central inversion at (0,0) is an automorphism, for every s
  transport   the transport cycle length at an edge equals the multiplicative order of 4 (q up to 31)
  half        |Aut(B)| for the two-layer core B, and the maps psi_c moving the classes (q = 5, 7)
  complete    CP-SAT: every three-layer completion of B, over all candidate neighbourhoods (q = 5, 7, 11, 13)
igraph: pip install python-igraph.
"""
import itertools, sys, time
from collections import defaultdict, Counter
from twisted_geometry import build, parabola, graph_of, check, transport_type


def T(q, s):
    pts, lines = build(q, parabola(q), ((s, 0), (0, s)))
    return pts, lines, graph_of(len(pts), lines)


def to_igraph(adj):
    import igraph as ig
    return ig.Graph(n=len(adj), edges=[(u, w) for u in range(len(adj)) for w in adj[u] if u < w])


def orbits(n, gens):
    par = list(range(n))
    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    for g in gens:
        for i, j in enumerate(g):
            a, b = f(i), f(j)
            if a != b:
                par[a] = b
    return len({f(i) for i in range(n)})


def part_twists():
    for q in (3, 5, 7, 11, 13):
        keys = set()
        for s in range(1, q - 1):
            pts, lines, adj = T(q, s)
            G = to_igraph(adj)
            na = G.count_automorphisms(sh='fl')
            norb = orbits(len(pts), G.automorphism_group(sh='fl'))
            perm = G.canonical_permutation(sh='fl')
            keys.add(tuple(sorted(tuple(sorted(e)) for e in G.permute_vertices(perm).get_edgelist())))
            print(f'q={q} s={s}: {check(pts, lines)}; |Aut| = {na}; vertex orbits {norb}', flush=True)
        print(f'q={q}: 6q^3(q-1) = {6 * q**3 * (q - 1)}; isomorphism classes over all s: {len(keys)}', flush=True)


def tau(q, s, x, y, k):
    inv = lambda a: pow(a % q, -1, q)
    if k == 0:
        return ((-x) % q, (-y - (2 + s) * inv(1 + s) * x * x) % q, 0)
    if k == 1:
        return (((1 + s) * x) % q, (-y + (2 + s) * x * x) % q, 2)
    return ((x * inv(1 + s)) % q, (-y + (2 + s) * inv((1 + s) ** 2) * x * x) % q, 1)


def part_inversion():
    for q in (5, 7, 11, 13):
        ok = []
        for s in range(1, q - 1):
            pts, lines, adj = T(q, s)
            idx = {p: i for i, p in enumerate(pts)}
            def image(p):
                x, y, k = tau(q, s, p[0][0], p[0][1], p[1])
                return idx[((x, y), k)]
            img = [image(p) for p in pts]
            line_set = set(lines)
            ok.append(all(frozenset(img[i] for i in L) in line_set for L in lines)
                      and all(img[img[i]] == i for i in range(len(pts))))
        print(f'q={q}: explicit central inversion is an involutory automorphism for every s: {all(ok)}', flush=True)


def part_transport():
    for q in (5, 7, 11, 13, 17, 19, 23, 29, 31):
        pts, lines, adj = T(q, q - 2)          # s = -2
        tt = transport_type(adj, 0, next(iter(adj[0])))
        o, b = 1, 4 % q
        while b != 1:
            b = b * 4 % q; o += 1
        print(f'q={q}: transport type {tt}; order of 4 mod q = {o}; match: {set(tt) == {o} and len(tt) == (q - 1) // o}',
              flush=True)


def half(q):
    P = [(t, t * t % q) for t in range(q)]
    pts = [(x, y) for x in range(q) for y in range(q)]
    ix = {p: i for i, p in enumerate(pts)}
    E = [(ix[m], q * q + ix[((m[0] + n[0]) % q, (m[1] + n[1]) % q)]) for m in pts for n in P]
    return pts, ix, E


def part_half():
    import igraph as ig
    for q in (5, 7):
        pts, ix, E = half(q)
        G = ig.Graph(n=2 * q * q, edges=E)
        print(f'q={q}: |Aut(B)| = {G.count_automorphisms(sh="fl")}, 2q^3(q-1)^2 = {2 * q**3 * (q - 1)**2}', flush=True)
        Eset = set(E)
        good = True
        for c in range(1, q):
            def psi0(p): return ix[(p[0], (c * p[1] + (c - 1) * p[0] ** 2) % q)]
            def psi1(p): return q * q + ix[((c * p[0]) % q, (c * p[1] + c * (c - 1) * p[0] ** 2) % q)]
            good &= all((psi0(pts[a]), psi1(pts[b - q * q])) in Eset for a, b in E)
        print(f'q={q}: psi_c is an automorphism of B for every c (it moves class l to 1 + (l-1)/c): {good}', flush=True)


def completions(q, limit=10**6):
    """Candidates: Z1 = {(x, l x^2 + b x + c)}, l != 1 (lines included), Z0 = {m : |(m+P) n Z1| = 1}."""
    from ortools.sat.python import cp_model
    F = range(q)
    P = [(t, t * t % q) for t in F]; Pset = set(P)
    add = lambda a, b: ((a[0] + b[0]) % q, (a[1] + b[1]) % q)
    sub = lambda a, b: ((a[0] - b[0]) % q, (a[1] - b[1]) % q)
    pts = [(x, y) for x in F for y in F]
    cands = {}
    for l in F:
        if l == 1:
            continue
        for b in F:
            for c in F:
                Z1 = frozenset((x, (l * x * x + b * x + c) % q) for x in F)
                cnt = {m: sum(1 for n in P if add(m, n) in Z1) for m in pts}
                assert max(cnt.values()) <= 2
                Z0 = frozenset(m for m in pts if cnt[m] == 1)
                assert len(Z0) == q
                edges = [(m, next(add(m, n) for n in P if add(m, n) in Z1)) for m in Z0]
                cands[(l, b, c)] = (Z0, Z1, edges)
    keys = list(cands)
    m = cp_model.CpModel()
    v = {k: m.NewBoolVar('') for k in keys}
    cover = defaultdict(list)
    for k in keys:
        for e in cands[k][2]:
            cover[e].append(v[k])
    for a in pts:
        for n in P:
            m.AddExactlyOne(cover[(a, add(a, n))])
    for i, k in enumerate(keys):
        A0, A1, _ = cands[k]
        for k2 in keys[i + 1:]:
            if len(A0 & cands[k2][0]) + len(A1 & cands[k2][1]) not in (0, 2):
                m.AddBoolOr([v[k].Not(), v[k2].Not()])
    def zero_or_two(lits, base):
        if base == 1:
            m.Add(sum(lits) == 1)
        else:
            z = m.NewBoolVar(''); m.Add(sum(lits) == 2 * z)
    in0, in1 = defaultdict(set), defaultdict(set)
    for k in keys:
        for x in cands[k][0]: in0[x].add(k)
        for y in cands[k][1]: in1[y].add(k)
    rP = lambda d: sum(1 for a in P for b in P if sub(a, b) == d)
    for a, b in itertools.combinations(pts, 2):
        r = rP(sub(b, a))
        zero_or_two([v[k] for k in in0[a] & in0[b]], r)
        zero_or_two([v[k] for k in in1[a] & in1[b]], r)
    for a in pts:
        for y in pts:
            if sub(y, a) not in Pset:
                zero_or_two([v[k] for k in in0[a] & in1[y]], 0)
    class CB(cp_model.CpSolverSolutionCallback):
        def __init__(s):
            super().__init__(); s.sols = []
        def on_solution_callback(s):
            s.sols.append([k for k in keys if s.Value(v[k])])
            if len(s.sols) >= limit:
                s.StopSearch()
    solver = cp_model.CpSolver(); solver.parameters.enumerate_all_solutions = True; solver.parameters.num_workers = 1
    cb = CB(); t0 = time.time(); st = solver.Solve(m, cb)
    prof = Counter(tuple(sorted(Counter(k[0] for k in sol).items())) for sol in cb.sols)
    print(f'q={q}: {len(keys)} candidate neighbourhoods; {solver.StatusName(st)}; completions: {len(cb.sols)}; '
          f'all uniform (one leading coefficient each): {all(len(p) == 1 for p in prof)}; '
          f'coefficients used: {sorted(p[0][0] for p in prof)} ({time.time() - t0:.0f}s)', flush=True)


def part_complete():
    for q in (5, 7, 11, 13):
        completions(q)


if __name__ == '__main__':
    parts = sys.argv[1:] or ['twists', 'inversion', 'transport', 'half', 'complete']
    for p in parts:
        globals()['part_' + p]()
