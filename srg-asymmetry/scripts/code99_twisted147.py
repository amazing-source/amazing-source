"""CODE99.md Section 9.3-9.4: the twisted geometry G_147 and the attempt to close its 2-ball.

W = F_7^2 x| <s>, s acting as multiplication by 4 (order 3); generators g_i = n_i s, where n_0..n_6 are the seven
affine points of the parabola 6x^2 + 3xy + 3y^2 + 6y + 1 = 0 in AG(2,7).  Checks:
  * g_i^3 = 1 and the F21 relators g_t g_{t+m} = g_{t+3m} g_{t+2m} (t in Z/7, m in {1,2,4});
  * |W| = 147; the Cayley graph has valency 14, lambda = 1, mu = 2 at distance 2, layers 1, 14, 84, 48;
  * every transport (at the 14 edges through the identity; the graph is vertex-transitive) has type (3,3);
  * no three of the n_i are collinear and they form a parabola.
Closing the ball: the radius-2 ball has 99 vertices.  'strong' keeps all its edges and asks CP-SAT for extra
distance-2 edges making an srg(99,14,1,2); 'weak' keeps only the edges at the centre's neighbours and the star
edges (all far edges free).
Usage: python3 code99_twisted147.py [weak_seconds]   (default 0: skip the weak search)
"""
import itertools, sys
from collections import Counter, deque
from ortools.sat.python import cp_model

p = 7
NI = [(1, 0), (5, 6), (4, 4), (5, 1), (1, 4), (6, 6), (6, 0)]
E1 = ((0, 0), 0)


def mul(a, b):
    (v, k), (w, l) = a, b
    f = pow(4, k, p)
    return (((v[0] + f * w[0]) % p, (v[1] + f * w[1]) % p), (k + l) % 3)


G = [(n, 1) for n in NI]
GI = [mul(x, x) for x in G]
X = G + GI
CLS = {x: k % 7 for k, x in enumerate(X)}


def verify():
    assert all(mul(x, y) == E1 for x, y in zip(G, GI))
    for t in range(7):
        for m in (1, 2, 4):
            assert mul(G[t], G[(t + m) % 7]) == mul(G[(t + 3 * m) % 7], G[(t + 2 * m) % 7])
    conic = [(x, y) for x in range(p) for y in range(p) if (6 * x * x + 3 * x * y + 3 * y * y + 6 * y + 1) % p == 0]
    assert sorted(conic) == sorted(NI)
    col = [t for t in itertools.combinations(NI, 3)
           if ((t[1][0] - t[0][0]) * (t[2][1] - t[0][1]) - (t[1][1] - t[0][1]) * (t[2][0] - t[0][0])) % p == 0]
    assert not col
    d = {E1: 0}
    q = deque([E1])
    while q:
        a = q.popleft()
        for x in X:
            b = mul(a, x)
            if b not in d:
                d[b] = d[a] + 1
                q.append(b)
    N0 = set(X)
    lam = Counter(len(N0 & {mul(y, x) for x in X}) for y in X)
    mu = Counter(len(N0 & {mul(w, x) for x in X}) for w in d if d[w] == 2)
    print('|W| =', len(d), ' layers', sorted(Counter(d.values()).items()), ' lambda', dict(lam), ' mu', dict(mu))
    types = Counter()
    for x in X:
        adj = {}
        for j in range(7):
            if j == CLS[x]:
                continue
            for y in (G[j], GI[j]):
                w = mul(x, y)
                lab = [z for z in X if z != x and mul(GI[X.index(z) % 7] if X.index(z) < 7 else G[X.index(z) % 7], w) in N0]
                assert len(lab) == 1
                adj.setdefault(('x', j), []).append(('u', CLS[lab[0]]))
        for k, us in list(adj.items()):
            for u in us:
                adj.setdefault(u, []).append(k)
        seen, parts = set(), []
        for v0 in [v for v in adj if v[0] == 'x']:
            if v0 in seen:
                continue
            st, comp = [v0], set()
            while st:
                v = st.pop()
                if v in comp:
                    continue
                comp.add(v)
                st += adj[v]
            seen |= comp
            parts.append(sum(1 for v in comp if v[0] == 'u'))
        types[tuple(sorted(parts, reverse=True))] += 1
    print('transport types at the 14 edges through 1:', dict(types))
    return d


def close_ball(d, mode, seconds):
    ball = [u for u in d if d[u] <= 2]
    idx = {u: i for i, u in enumerate(ball)}
    n = len(ball)
    E = set()
    for u in ball:
        for x in X:
            w = mul(u, x)
            if w in idx:
                E.add(frozenset((idx[u], idx[w])))
    lay = [d[u] for u in ball]
    nb = [set() for _ in range(n)]
    for e in E:
        a, b = tuple(e)
        nb[a].add(b)
        nb[b].add(a)
    label = {i: frozenset(j for j in nb[i] if lay[j] == 1) for i in range(n) if lay[i] == 2}
    D = [i for i in range(n) if lay[i] == 2]
    fixed = {e for e in E if not (mode == 'weak' and all(lay[a] == 2 for a in e)
                                  and not (label[tuple(e)[0]] & label[tuple(e)[1]]))}
    free = [frozenset((a, b)) for a, b in itertools.combinations(D, 2)
            if frozenset((a, b)) not in fixed and not (label[a] & label[b])]
    m = cp_model.CpModel()
    var = {e: 1 for e in fixed}
    for e in free:
        var[e] = m.NewBoolVar('')
    A = lambda a, b: var.get(frozenset((a, b)), 0)
    for a in range(n):
        m.Add(sum(A(a, b) for b in range(n) if b != a) == 14)
    prod = {}
    def AND(x, y):
        if isinstance(x, int) and isinstance(y, int):
            return x * y
        if isinstance(x, int):
            return y if x else 0
        if isinstance(y, int):
            return x if y else 0
        key = (min(x.Index(), y.Index()), max(x.Index(), y.Index()))
        if key not in prod:
            z = m.NewBoolVar('')
            m.AddBoolAnd([x, y]).OnlyEnforceIf(z)
            m.AddBoolOr([x.Not(), y.Not()]).OnlyEnforceIf(z.Not())
            prod[key] = z
        return prod[key]
    for a, b in itertools.combinations(range(n), 2):
        terms = [AND(A(a, c), A(b, c)) for c in range(n) if c not in (a, b)]
        terms = [t for t in terms if not (isinstance(t, int) and t == 0)]
        lhs = sum(terms) + A(a, b)          # common neighbours = 2 - [adjacent]
        if isinstance(lhs, int):
            if lhs != 2:
                print(f'  {mode}: contradiction already in the fixed part (pair at layers {lay[a]},{lay[b]})')
                return 'INFEASIBLE (fixed part)'
            continue
        m.Add(lhs == 2)
    sol = cp_model.CpSolver()
    sol.parameters.max_time_in_seconds = seconds
    sol.parameters.num_workers = 4
    r = sol.Solve(m)
    print(f'  {mode}: fixed edges {len(fixed)}, free pairs {len(free)}, status {sol.StatusName(r)} ({sol.WallTime():.0f}s)')
    return sol.StatusName(r)


if __name__ == '__main__':
    d = verify()
    close_ball(d, 'strong', 600)
    weak = float(sys.argv[1]) if len(sys.argv) > 1 else 0
    if weak > 0:
        close_ball(d, 'weak', weak)
