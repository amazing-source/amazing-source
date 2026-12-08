#!/usr/bin/env python3
"""Checks that can fail: canonical form, axioms on real graphs, symmetric vs full NS."""
import sys, random, itertools
sys.path.insert(0, sys.argv[1] if len(sys.argv) > 1 else '.')
from frame_ns import Frame, build_system, refutes

random.seed(1)

def rand_g(m):
    perm = list(range(m)); random.shuffle(perm)
    return (perm, [random.randint(0, 1) for _ in range(m)])

def all_g(m):
    for perm in itertools.permutations(range(m)):
        for sg in itertools.product((0, 1), repeat=m):
            yield (list(perm), list(sg))

# 1. canonical form is invariant, and separates orbits (brute force at m = 3, degree <= 2)
for m in (3, 4, 7):
    F = Frame(m)
    for trial in range(300):
        k = random.randint(0, 4)
        S = random.sample(range(F.nvar), k)
        g = rand_g(m)
        gS = [F.act_edge(g, e) for e in S]
        assert F.canon(S) == F.canon(gS), ("invariance", m, S)
        w = random.randrange(F.n2); dpt = random.randrange(F.P)
        assert F.canon(S, {w: 0}, {dpt: 1}) == F.canon(gS, {F.act_vertex(g, w): 0}, {F.act_point(g, dpt): 1})
print("canon invariant: ok")
F = Frame(3)
G = list(all_g(3))
for deg in (1, 2):
    seen = set(); orbits = 0; classes = set()
    for S in itertools.combinations(range(F.nvar), deg):
        classes.add(F.canon(S))
        if S in seen:
            continue
        orbits += 1
        for g in G:
            seen.add(tuple(sorted(F.act_edge(g, e) for e in S)))
    assert orbits == len(classes), (deg, orbits, len(classes))
    print(f"m=3 degree {deg}: {orbits} orbits by brute force = {len(classes)} canonical classes")

# 2. axioms hold on the real graphs (m = 2: 3x3 rook graph; m = 11: BvLS coset graph of the ternary Golay code)
def frame_of_graph(adj, v, lines_pts, F):
    """lines_pts[i] = (point (i,0), point (i,1)) as graph vertices; returns x assignment."""
    nb = {}
    for i, (a, b) in enumerate(lines_pts):
        nb[2 * i] = a; nb[2 * i + 1] = b
    far = {}
    for idx, (p, q) in enumerate(F.fv):
        common = [z for z in range(len(adj)) if adj[z][nb[p]] and adj[z][nb[q]] and z != v]
        assert len(common) == 1
        far[idx] = common[0]
    assert len(set(far.values())) == F.n2
    return [adj[far[a]][far[b]] for (a, b) in F.pairs]

def check_axioms(F, xval):
    bad = 0
    for w in range(F.n2):
        for dpt in range(F.P):
            s = sum(xval[F.x(u, w)] for u in F.containing[dpt] if u != w)
            bad += s != F.c_L(w, dpt)
    for a in range(F.n2):
        for b in range(a + 1, F.n2):
            s = sum(xval[F.x(a, t)] * xval[F.x(t, b)] for t in range(F.n2) if t not in (a, b))
            bad += s + xval[F.x(a, b)] + F.inter(a, b) - 2 != 0
    return bad

# rook graph 3x3
V = [(i, j) for i in range(3) for j in range(3)]
adj = [[int(a != b and (a[0] == b[0] or a[1] == b[1])) for b in V] for a in V]
v = V.index((0, 0))
lines = [(V.index((0, 1)), V.index((0, 2))), (V.index((1, 0)), V.index((2, 0)))]
F2 = Frame(2)
print("m=2 rook graph axiom violations:", check_axioms(F2, frame_of_graph(adj, v, lines, F2)))

# BvLS: syndromes of the ternary Golay code [11,6,5]; generator polynomial of the cyclic code
g = [2, 0, 1, 2, 1, 1]  # x^5 + x^4 - x^3 + x^2 - 1 over F_3 (coefficients low to high: -1,0,1,-1,1,1)
n, k = 11, 6
G = []
for s in range(k):
    row = [0] * n
    for i, c in enumerate(g):
        row[(s + i) % n] = c % 3
    G.append(row)
# parity check: kernel of G (5 x 11) over F_3 by brute force row reduction
import numpy as np
def nullspace_mod3(M):
    M = [r[:] for r in M]; rows, cols = len(M), len(M[0]); piv = []; r = 0
    for c in range(cols):
        pr = next((i for i in range(r, rows) if M[i][c] % 3), None)
        if pr is None: continue
        M[r], M[pr] = M[pr], M[r]
        inv = 1 if M[r][c] % 3 == 1 else 2
        M[r] = [(x * inv) % 3 for x in M[r]]
        for i in range(rows):
            if i != r and M[i][c] % 3:
                f = M[i][c]; M[i] = [(a - f * b) % 3 for a, b in zip(M[i], M[r])]
        piv.append(c); r += 1
    free = [c for c in range(cols) if c not in piv]
    basis = []
    for fc in free:
        vec = [0] * cols; vec[fc] = 1
        for i, pc in enumerate(piv):
            vec[pc] = (-M[i][fc]) % 3
        basis.append(vec)
    return basis
H = nullspace_mod3(G)  # 5 x 11
assert len(H) == 5
cols = [tuple(H[i][j] for i in range(5)) for j in range(11)]
synd = list(itertools.product(range(3), repeat=5))
sidx = {s: i for i, s in enumerate(synd)}
gens = set()
for c in cols:
    gens.add(c); gens.add(tuple((-x) % 3 for x in c))
adj = [[0] * 243 for _ in range(243)]
for s in synd:
    for c in gens:
        t = tuple((a + b) % 3 for a, b in zip(s, c))
        adj[sidx[s]][sidx[t]] = 1
A = np.array(adj)
deg = A.sum(1)
A2 = A @ A
lam = {A2[i, j] for i in range(243) for j in range(243) if A[i, j]}
mu = {A2[i, j] for i in range(243) for j in range(243) if i != j and not A[i, j]}
print("BvLS degree", set(deg.tolist()), "lambda", lam, "mu", mu)
v = sidx[(0,) * 5]
lines = [(sidx[c], sidx[tuple((-x) % 3 for x in c)]) for c in cols]
F11 = Frame(11)
print("m=11 BvLS axiom violations:", check_axioms(F11, frame_of_graph(adj, v, lines, F11)))
