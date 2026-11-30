"""SYMMETRY99.md: the twisted family T(q) of (1,2)-geometries and the rigidity of its mechanism.

T(q), q a prime power, q = 1 (mod 3), q odd: points (m, k), m in F_q^2, k in Z_3; lines
    {(m,0), (m+n,1), (m+n+S n,2)},   n in P,
P = the parabola {(t, t^2)}, S = omega*I (omega a primitive cube root of unity, so 1 + S + S^2 = 0).
T(7) is the 147-vertex geometry of CODE99.md §8 (Cay(F_7^2 x| C_3, parabola * s)).

Parts (each prints its result):
  1. (1,2)-check of T(q) for q = 7, 13, 19, 31, 37 (both cube roots); transport types.
  2. For q = 7: all 7-point sets P (up to affine maps) for which the construction is a (1,2)-geometry, for the
     scalar twists and a non-scalar one.  Result: exactly the conics (parabolas), scalar twist only.
  3. GF(4): no 4-point set works (the parabola is not a Sidon set in characteristic 2).
  4. T(7): spectrum, 7-ranks (no self-orthogonal GF(7) code), vertex stabilizer (order 84, Z_2 x AGL(1,7)),
     central inversion.
Usage: python3 twisted_geometry.py [part ...]   (default: all)
"""
import itertools, sys
from collections import Counter, deque
import numpy as np


def build(q, P, S):
    def mv(M, v): return ((M[0][0] * v[0] + M[0][1] * v[1]) % q, (M[1][0] * v[0] + M[1][1] * v[1]) % q)
    def add(a, b): return ((a[0] + b[0]) % q, (a[1] + b[1]) % q)
    pts = [((x, y), k) for x in range(q) for y in range(q) for k in range(3)]
    idx = {p: i for i, p in enumerate(pts)}
    lines = set()
    for x in range(q):
        for y in range(q):
            m = (x, y)
            for n in P:
                lines.add(frozenset((idx[(m, 0)], idx[(add(m, n), 1)], idx[(add(add(m, n), mv(S, n)), 2)])))
    return pts, lines


def graph_of(n, lines):
    adj = [set() for _ in range(n)]
    for L in lines:
        a, b, c = tuple(L)
        for u, v in ((a, b), (b, c), (a, c)):
            if v in adj[u]:
                return None
            adj[u].add(v); adj[v].add(u)
    return adj


def check(pts, lines):
    n = len(pts)
    adj = graph_of(n, lines)
    if adj is None:
        return 'two lines share an edge'
    for u in range(n):
        for v in adj[u]:
            if v > u and len(adj[u] & adj[v]) != 1:
                return 'an edge lies in more than one triangle'
    mus = Counter(); diam = 0
    for s in range(n):
        dist = {s: 0}; dq = deque([s])
        while dq:
            u = dq.popleft()
            for v in adj[u]:
                if v not in dist:
                    dist[v] = dist[u] + 1; dq.append(v)
        if len(dist) < n:
            return 'disconnected'
        diam = max(diam, max(dist.values()))
        for v, dv in dist.items():
            if dv == 2:
                mus[len(adj[s] & adj[v])] += 1
    return {'vertices': n, 'valency': len(adj[0]), 'mu at distance 2': dict(mus), 'diameter': diam}


def lines_at(adj, u):
    out, seen = [], set()
    for x in adj[u]:
        if x in seen:
            continue
        y = next(w for w in adj[x] if w in adj[u] and w != u)
        out.append((x, y)); seen |= {x, y}
    return out


def transport_type(adj, u, x):
    Lu = [L for L in lines_at(adj, u) if x not in L]
    Lx = [L for L in lines_at(adj, x) if u not in L]
    nbr = {('u', i): [] for i in range(len(Lu))}
    nbr.update({('x', j): [] for j in range(len(Lx))})
    for i, M in enumerate(Lu):
        for j, N in enumerate(Lx):
            for _ in range(sum(1 for a in M for b in N if b in adj[a])):
                nbr[('u', i)].append(('x', j)); nbr[('x', j)].append(('u', i))
    seen, parts = set(), []
    for v0 in [v for v in nbr if v[0] == 'u']:
        if v0 in seen:
            continue
        st, comp = [v0], set()
        while st:
            v = st.pop()
            if v not in comp:
                comp.add(v); st += nbr[v]
        seen |= comp; parts.append(sum(1 for v in comp if v[0] == 'u'))
    return tuple(sorted(parts, reverse=True))


def parabola(q):
    return [(t, t * t % q) for t in range(q)]


def part1():
    for q in (7, 13, 19, 31, 37):
        w = next(a for a in range(2, q) if pow(a, 3, q) == 1)
        for wv in sorted({w, w * w % q}):
            pts, lines = build(q, parabola(q), ((wv, 0), (0, wv)))
            res = check(pts, lines)
            adj = graph_of(len(pts), lines)
            tt = Counter(transport_type(adj, 0, x) for x in adj[0])
            print(f'T({q}), omega = {wv}: {res}; transport types at a vertex {dict(tt)}', flush=True)


def part2():
    q = 7
    def mm(A, B): return tuple(tuple(sum(A[i][l] * B[l][j] for l in range(2)) % q for j in range(2)) for i in range(2))
    def mv(M, v): return ((M[0][0] * v[0] + M[0][1] * v[1]) % q, (M[1][0] * v[0] + M[1][1] * v[1]) % q)
    def sub(a, b): return ((a[0] - b[0]) % q, (a[1] - b[1]) % q)
    def add(a, b): return ((a[0] + b[0]) % q, (a[1] + b[1]) % q)
    def neg(a): return ((-a[0]) % q, (-a[1]) % q)
    def conic_count(P):
        rows = [[x * x % q, x * y % q, y * y % q, x, y, 1] for x, y in P]
        M = [r[:] for r in rows]; r = 0
        for c in range(6):
            pv = next((i for i in range(r, len(M)) if M[i][c] % q), None)
            if pv is None:
                continue
            M[r], M[pv] = M[pv], M[r]; iv = pow(M[r][c], -1, q); M[r] = [(v * iv) % q for v in M[r]]
            for i in range(len(M)):
                if i != r and M[i][c] % q:
                    f = M[i][c]; M[i] = [(a - f * b) % q for a, b in zip(M[i], M[r])]
            r += 1
        return 6 - r
    pts = [(x, y) for x in range(q) for y in range(q)]
    for name, S, norm in [('scalar 4', ((4, 0), (0, 4)), True), ('scalar 2', ((2, 0), (0, 2)), True),
                          ('diag(2,4)', ((2, 0), (0, 4)), False)]:
        S2 = mm(S, S); negS = tuple(tuple((-v) % q for v in row) for row in S)
        start = [(0, 0)] + ([(1, 0)] if norm else [])
        found = []
        def rec(P, diffs, cand):
            if len(P) == 7:
                D = set(diffs)
                if any(mv(negS, d) not in D for d in D):
                    return
                img = Counter(add(mv(S2, n), mv(S, m)) for n in P for m in P if n != m)
                if any(c != 2 for c in img.values()) or any(neg(p) in img for p in P):
                    return
                found.append(list(P)); return
            for i, c in enumerate(cand):
                nd = [sub(c, p) for p in P] + [sub(p, c) for p in P]
                if len(set(nd)) < len(nd) or any(d in diffs for d in nd):
                    continue
                rec(P + [c], diffs | set(nd), cand[i + 1:])
        first = {sub((1, 0), (0, 0)), sub((0, 0), (1, 0))} if norm else set()
        rec(start, first, [p for p in pts if p not in start and p > start[-1]])
        conics = Counter(conic_count(P) for P in found)
        full = Counter(str(check(*build(q, P, S))['mu at distance 2']) for P in found)
        print(f'q = 7, twist {name}: {len(found)} normalised sets P work; conics through them {dict(conics)}; '
              f'full check {dict(full)}', flush=True)


def part3():
    q, poly = 4, 0b111
    def mul(a, b):
        r = 0
        while b:
            if b & 1:
                r ^= a
            b >>= 1; a <<= 1
            if a & q:
                a ^= poly
        return r
    w = next(a for a in range(2, q) if mul(mul(a, a), a) == 1)
    pts2 = [(x, y) for x in range(q) for y in range(q)]
    ok = 0; tried = 0
    for P in itertools.combinations(pts2, q):
        if (0, 0) not in P:
            continue
        tried += 1
        pts = [(m, k) for m in pts2 for k in range(3)]; idx = {p: i for i, p in enumerate(pts)}
        lines = set()
        for m in pts2:
            for n in P:
                a = (m[0] ^ n[0], m[1] ^ n[1]); c = (m[0] ^ mul(1 ^ w, n[0]), m[1] ^ mul(1 ^ w, n[1]))
                lines.add(frozenset((idx[(m, 0)], idx[(a, 1)], idx[(c, 2)])))
        r = check(pts, lines)
        ok += isinstance(r, dict) and set(r['mu at distance 2']) == {2}
    print(f'GF(4): {tried} sets P containing 0 tried, (1,2)-geometries {ok}', flush=True)


def part4():
    q = 7
    pts, lines = build(q, parabola(q), ((4, 0), (0, 4)))
    n = len(pts); adj = graph_of(n, lines)
    A = np.zeros((n, n), dtype=np.int64)
    for u in range(n):
        for v in adj[u]:
            A[u, v] = 1
    ev = np.linalg.eigvalsh(A.astype(float))
    print('T(7) spectrum:', sorted(Counter(np.round(ev, 6).tolist()).items(), reverse=True))
    def rank_mod(Mat, p=7):
        M = [list(map(int, r)) for r in (np.array(Mat) % p)]; rows, cols = len(M), len(M[0]); r = 0
        for c in range(cols):
            pv = next((i for i in range(r, rows) if M[i][c]), None)
            if pv is None:
                continue
            M[r], M[pv] = M[pv], M[r]; iv = pow(M[r][c], -1, p); M[r] = [(v * iv) % p for v in M[r]]
            for i in range(rows):
                if i != r and M[i][c]:
                    f = M[i][c]; M[i] = [(a - f * b) % p for a, b in zip(M[i], M[r])]
            r += 1
            if r == rows:
                break
        return r
    I = np.eye(n, dtype=np.int64); J = np.ones((n, n), dtype=np.int64)
    S = J - I - 2 * A
    print('T(7): rank_7(S) =', rank_mod(S), '(full: no self-orthogonal GF(7) code)')
    # vertex stabilizer: automorphisms fixing vertex 0 are determined by the action on N(0)
    dist = {0: 0}; dq = deque([0])
    while dq:
        u = dq.popleft()
        for v in adj[u]:
            if v not in dist:
                dist[v] = dist[u] + 1; dq.append(v)
    L = lines_at(adj, 0)
    N1 = set(adj[0]); L2 = [w for w in range(n) if dist[w] == 2]; L3 = [w for w in range(n) if dist[w] == 3]
    lab = {w: frozenset(adj[w] & N1) for w in L2}; bylab = {lab[w]: w for w in L2}
    nb2 = {w: frozenset(adj[w] & set(L2)) for w in L3}; bynb2 = {nb2[w]: w for w in L3}
    stab = []
    for perm in itertools.permutations(range(7)):
        for flips in itertools.product((0, 1), repeat=7):
            phi = {0: 0}
            for i in range(7):
                a, b = L[i]; c, e = L[perm[i]]
                if flips[i]:
                    c, e = e, c
                phi[a] = c; phi[b] = e
            ok = True
            for w in L2:
                phi[w] = bylab[frozenset(phi[p] for p in lab[w])]
            for w in L3:
                img = frozenset(phi[p] for p in nb2[w])
                if img not in bynb2:
                    ok = False; break
                phi[w] = bynb2[img]
            if ok and all({phi[w] for w in adj[u]} == adj[phi[u]] for u in range(n)):
                stab.append((perm, flips))
    def order(perm, flips):
        # order of the induced action on the 14 neighbours
        k, p, f = 1, perm, flips
        while not (p == tuple(range(7)) and f == (0,) * 7):
            f = tuple(f[i] ^ flips[p[i]] for i in range(7)); p = tuple(perm[p[i]] for i in range(7)); k += 1
        return k
    print(f'T(7): vertex stabilizer of order {len(stab)} (|Aut| = {147 * len(stab)}); element orders',
          dict(Counter(order(p, f) for p, f in stab)),
          '; central inversion present:', (tuple(range(7)), (1,) * 7) in stab)
    acts = Counter(p for p, f in stab)
    print('  action on the 7 lines: a group of order', len(acts), '(AGL(1,7) has order 42)')


if __name__ == '__main__':
    parts = sys.argv[1:] or ['1', '2', '3', '4']
    for p in parts:
        {'1': part1, '2': part2, '3': part3, '4': part4}[p]()
