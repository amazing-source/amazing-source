# Build srg(9,4,1,2) (3x3 rook graph) and srg(243,22,1,2) (coset graph of the ternary Golay code), write adjacency lists.
import itertools, numpy as np
def polymod(a, g):  # coefficient lists low->high over F3
    a = a[:]
    while len(a) >= len(g):
        c = a[-1] % 3
        if c:
            sh = len(a) - len(g)
            for i, gc in enumerate(g): a[sh+i] = (a[sh+i] - c*gc) % 3
        a.pop()
    return [x % 3 for x in a] + [0]*(len(g)-1-len(a))
x11m1 = [2] + [0]*10 + [1]          # x^11 - 1
g1 = None
for coeffs in itertools.product(range(3), repeat=5):
    g = list(coeffs) + [1]
    if coeffs[0] and not any(polymod(x11m1, g)): g1 = g; break
assert g1
H = [polymod([0]*i + [1], g1) for i in range(11)]          # syndromes of x^i
verts = list(itertools.product(range(3), repeat=5)); idx = {v:i for i,v in enumerate(verts)}
gens = set()
for h in H:
    for s in (1, 2): gens.add(tuple((s*c) % 3 for c in h))
A243 = np.zeros((243,243), dtype=np.int64)
for v in verts:
    for g in gens: A243[idx[v], idx[tuple((a+b) % 3 for a,b in zip(v,g))]] = 1
A9 = np.zeros((9,9), dtype=np.int64)
for i in range(9):
    for j in range(9):
        if i != j and (i//3 == j//3 or i%3 == j%3): A9[i,j] = 1
for name, A, k in (("rook9", A9, 4), ("bvls243", A243, 22)):
    n = len(A); A2 = A @ A; J = np.ones((n,n), dtype=np.int64); I = np.eye(n, dtype=np.int64)
    assert (A == A.T).all() and (A.sum(1) == k).all()
    assert (A2 + A - (k-2)*I == 2*J).all(), name
    with open(name + ".adj", "w") as f:
        print(n, file=f)
        for i in range(n): print(*np.nonzero(A[i])[0], file=f)
    # far graph spectrum at vertex 0
    far = [j for j in range(n) if j != 0 and A[0, j] == 0]
    ev = np.round(np.linalg.eigvalsh(A[np.ix_(far, far)].astype(float)), 6)
    vals, cnt = np.unique(ev, return_counts=True)
    print(name, "srg OK; far graph at a vertex:", len(far), "vertices, spectrum", dict(zip(vals.tolist(), cnt.tolist())))
    # far graph of a triangle: spectrum vs -1-theta for the 3k/... neighbour graph B
    tri = [0] + [j for j in range(n) if A[0, j]][:1]
    t2 = [j for j in range(n) if A[tri[0], j] and A[tri[1], j]][0]; T = [tri[0], tri[1], t2]
    Y = [j for j in range(n) if j not in T and any(A[t, j] for t in T)]
    F = [j for j in range(n) if j not in T and j not in Y]
    evF = np.round(np.linalg.eigvalsh(A[np.ix_(F, F)].astype(float)), 6)
    evB = np.round(np.linalg.eigvalsh(A[np.ix_(Y, Y)].astype(float)), 6)
    print(name, "triangle: |Y| =", len(Y), "|F| =", len(F), "far-of-triangle spectrum", dict(zip(*[a.tolist() for a in np.unique(evF, return_counts=True)])),
          " neighbour-graph spectrum", dict(zip(*[a.tolist() for a in np.unique(evB, return_counts=True)])))
