"""THREE_AND_SEVEN.md, section 4: (1,2)-geometries are finite.

A (1,2)-geometry with m lines per point: connected, every edge in exactly one triangle (the lines),
two vertices at distance 2 have exactly two common neighbours. Lemma 4.1 says that a vertex at distance
i from a base point has at least i neighbours at distance i - 1. Hence b_i <= 2m - i and
|G_{i+1}| <= |G_i| (2m - i)/(i + 1), which bounds the size of the geometry.

This script prints that bound and checks, on H(m,3), on T(q) (SYMMETRY99.md section 1) and on the
Berlekamp-van Lint-Seidel graph, the layer sizes, min c_i, and min alpha_i (the number of lines through
a vertex at distance i that meet distance i - 1). alpha_i >= i would give the sharp bound 3^m
(Conjecture 4.4); it holds in every example.

Run: python3 -I scripts/three_seven_layers.py
"""
import itertools
import os
import sys
from collections import deque

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from three_seven_243 import bvls                                    # noqa: E402


def hamming(m):
    V = list(itertools.product(range(3), repeat=m))
    idx = {v: i for i, v in enumerate(V)}
    return [[idx[v[:j] + ((v[j] + t) % 3,) + v[j + 1:]] for j in range(m) for t in (1, 2)] for v in V]


def T(q, s=2):
    """Points F_q^2 x Z_3, lines {(m,0), (m+n,1), (m+(1+s)n,2)} with n = (t, t^2); q prime."""
    pts = [(a, b, l) for a in range(q) for b in range(q) for l in range(3)]
    idx = {p: i for i, p in enumerate(pts)}
    adj = [set() for _ in pts]
    for a, b in itertools.product(range(q), repeat=2):
        for t in range(q):
            n1, n2 = t % q, (t * t) % q
            L = [(a, b, 0), ((a + n1) % q, (b + n2) % q, 1), ((a + (1 + s) * n1) % q, (b + (1 + s) * n2) % q, 2)]
            for u, w in itertools.combinations(L, 2):
                adj[idx[u]].add(idx[w])
                adj[idx[w]].add(idx[u])
    return [sorted(a) for a in adj]


def is_12(adj):
    N = [set(a) for a in adj]
    for x in range(len(adj)):
        if any(len(N[x] & N[y]) != 1 for y in N[x]):
            return False
        far = set().union(*[N[y] for y in N[x]]) - N[x] - {x}
        if any(len(N[x] & N[z]) != 2 for z in far):
            return False
    return True


def layer_data(adj, x=0):
    N = [set(a) for a in adj]
    d = [-1] * len(adj)
    d[x] = 0
    Q = deque([x])
    while Q:
        u = Q.popleft()
        for w in adj[u]:
            if d[w] < 0:
                d[w] = d[u] + 1
                Q.append(w)
    rows = []
    for i in range(max(d) + 1):
        Li = [y for y in range(len(adj)) if d[y] == i]
        c = [sum(d[w] == i - 1 for w in N[y]) for y in Li]
        al = []
        for y in Li:
            seen, cnt = set(), 0
            for w in sorted(N[y]):
                if w not in seen:
                    (t,) = N[y] & N[w]
                    seen |= {w, t}
                    cnt += (d[w] == i - 1 or d[t] == i - 1)
            al.append(cnt)
        rows.append((len(Li), min(c), min(al)))
    return rows


def bound(m):
    L, i = [1, 2 * m, 2 * m * (m - 1)], 2
    while (L[-1] * (2 * m - i)) // (i + 1) > 0:
        L.append((L[-1] * (2 * m - i)) // (i + 1))
        i += 1
    return sum(L), L


if __name__ == "__main__":
    for m in (2, 3, 7, 11):
        b, L = bound(m)
        print(f"Lemma 4.1 bound, m={m}: at most {b} points (layers <= {L}); 3^m = {3 ** m}")
    import numpy as np
    A = bvls()
    cases = [("H(3,3)", hamming(3)), ("H(4,3)", hamming(4)), ("H(5,3)", hamming(5)),
             ("T(5)", T(5)), ("T(7)", T(7)), ("T(11)", T(11)), ("T(13)", T(13)),
             ("BvLS", [list(np.nonzero(r)[0]) for r in A])]
    for name, adj in cases:
        m = len(adj[0]) // 2
        rows = layer_data(adj)
        ok_c = all(c >= i for i, (_, c, _) in enumerate(rows))
        ok_a = all(a >= i for i, (_, _, a) in enumerate(rows))
        print(f"{name:7s} (1,2)-geometry: {is_12(adj)}  m={m:2d}  n={len(adj):4d}  3^m={3 ** m:8d}  "
              f"layers={[r[0] for r in rows]}  min c_i={[r[1] for r in rows]}  min alpha_i={[r[2] for r in rows]}  "
              f"c_i>=i: {ok_c}  alpha_i>=i: {ok_a}  n<=3^m: {len(adj) <= 3 ** m}")
