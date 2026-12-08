#!/usr/bin/env python3
"""Extract a symmetric degree-d NS refutation for a frame, unfold it over B_m into a genuine certificate
sum_j c_j * (monomial_j * axiom_j) = 1 (mod p, multilinear), and verify that identity directly.
usage: cert.py CODE_DIR m d p"""
import sys, itertools, time
import numpy as np
sys.path.insert(0, sys.argv[1])
from frame_ns import Frame, orbit_reps_under_marks
from solve2 import dense_echelon, solve_core_solution

m, d, p = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
F = Frame(m)
t0 = time.time()
keyidx = {}; cache = {}
def K(S):
    S = tuple(sorted(set(S)))
    k = cache.get(S)
    if k is None:
        c = F.canon(S); k = keyidx.setdefault(c, len(keyidx)); cache[S] = k
    return k

rows = []; meta = []
Lreps = {}
for w in range(F.n2):
    for dpt in range(F.P):
        c = F.canon([], {w: 0}, {dpt: 1}); Lreps.setdefault(c, (w, dpt))
Qreps = {}
for a in range(F.n2):
    for b in range(a + 1, F.n2):
        c = F.canon([], {a: 0, b: 0}, {}); Qreps.setdefault(c, (a, b))

def axiom_L(w, dpt):
    """axiom as list of (monomial tuple, coef)"""
    terms = [((F.x(u, w),), 1) for u in F.containing[dpt] if u != w]
    terms.append(((), -F.c_L(w, dpt)))
    return terms

def axiom_Q(a, b):
    terms = []
    for s in range(F.n2):
        if s in (a, b): continue
        terms.append((tuple(sorted({F.x(a, s), F.x(s, b)})), 1))
    terms.append(((F.x(a, b),), 1))
    terms.append(((), F.inter(a, b) - 2))
    return terms

for (w, dpt) in Lreps.values():
    ax = axiom_L(w, dpt)
    for t in orbit_reps_under_marks(F, {w: 0}, {dpt: 1}, d - 1):
        row = {}
        for mono, c in ax:
            k = K(t + mono); row[k] = row.get(k, 0) + c
        rows.append(row); meta.append(("L", (w, dpt), t))
if d >= 2:
    for (a, b) in Qreps.values():
        ax = axiom_Q(a, b)
        for t in orbit_reps_under_marks(F, {a: 0, b: 0}, {}, d - 2):
            row = {}
            for mono, c in ax:
                k = K(t + mono); row[k] = row.get(k, 0) + c
            rows.append(row); meta.append(("Q", (a, b), t))
k0 = K(())
ncol = len(keyidx); nrow = len(rows)
print(f"m={m} d={d} p={p}: {nrow} symmetric rows, {ncol} orbit columns ({time.time()-t0:.1f}s)", flush=True)

# solve y^T R = e_{k0}: unknowns y_j, one equation per orbit column
dt = np.float64
A = np.zeros((ncol, nrow + 1), dtype=dt)
for j, row in enumerate(rows):
    for k, v in row.items():
        A[k, j] = (A[k, j] + v) % p
A[k0, nrow] = 1
ok, piv = dense_echelon(A, p)
if not ok:
    print("no refutation at this degree (y^T R = e_0 has no solution)"); sys.exit(0)
y = solve_core_solution(A, piv, nrow, p)
used = int(np.count_nonzero(y))
print(f"symmetric certificate found: {used} of {nrow} rows used", flush=True)

# unfold over the group: Q = sum_j y_j / |G| sum_g (g t_j)(g f_j)
G = [(list(perm), list(sg)) for perm in itertools.permutations(range(m)) for sg in itertools.product((0, 1), repeat=m)]
invG = pow(len(G) % p, p - 2, p)
Qpoly = {}
nterms = 0
for j in np.nonzero(y)[0]:
    kind, spec, t = meta[j]
    ax = axiom_L(*spec) if kind == "L" else axiom_Q(*spec)
    cj = int(y[j]) * invG % p
    for g in G:
        gt = tuple(F.act_edge(g, e) for e in t)
        for mono, c in ax:
            gm = tuple(sorted(set(gt) | {F.act_edge(g, e) for e in mono}))
            Qpoly[gm] = (Qpoly.get(gm, 0) + cj * c) % p
            nterms += 1
Qpoly = {k: v for k, v in Qpoly.items() if v}
ok = (Qpoly == {(): 1})
print(f"unfolded certificate: {len(G)} group elements, {nterms} products expanded; "
      f"sum equals 1 exactly mod {p}: {ok} (nonzero monomials left: {len(Qpoly)})", flush=True)
maxdeg = max(len(t) + (1 if kind == 'L' else 2) for (kind, spec, t) in (meta[j] for j in np.nonzero(y)[0]))
print(f"max degree of products used: {maxdeg}", flush=True)
