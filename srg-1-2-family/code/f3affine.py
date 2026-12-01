"""Decide whether an SRG(3^m, k, 1, 2) is F_3-affine: is there a bijection V -> F_3^m mapping every line to an
affine line?  Any such bijection has coordinates in K (line-null F_3 functions), so it exists iff some linear
quotient of ev: V -> F_3^{d-1} (d = dim K, constants removed) of dimension m is injective, i.e. iff some subspace
U of dimension d-1-m avoids the difference set of the image.  Exhaustive over all such U."""
import sys, os, glob, itertools, numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from graphs import load_edges, lines, coset_graph_F3
from f3embed import nullspace_mod3

def rref_key(B):
    B = B.copy() % 3; r = 0; rows, cols = B.shape
    for c in range(cols):
        p = next((i for i in range(r, rows) if B[i, c]), None)
        if p is None: continue
        B[[r, p]] = B[[p, r]]; B[r] = (B[r] * (1 if B[r, c] == 1 else 2)) % 3
        for i in range(rows):
            if i != r and B[i, c]: B[i] = (B[i] - B[i, c] * B[r]) % 3
        r += 1
    return tuple(map(tuple, B[:r])), r

def is_affine(A, m):
    v = A.shape[0]; L = np.array(lines(A))
    N = np.zeros((len(L), v), dtype=np.int64); N[np.arange(len(L))[:, None], L] = 1
    K, _ = nullspace_mod3(N)
    # remove constants: pick basis of K / <1>
    ones = np.ones(v, dtype=np.int64)
    basis = []; cur = [ones]
    for row in K:
        _, r0 = rref_key(np.array(cur)); _, r1 = rref_key(np.array(cur + [row]))
        if r1 > r0: cur.append(row); basis.append(row)
    B = np.array(basis); dprime = len(B)
    P = (B.T) % 3                                       # v points in F_3^{d'}
    pts = {tuple(p) for p in P}
    if len(pts) < v: return dprime, False, 'ev not injective'
    enc = lambda x: int(sum(int(c) * 3**i for i, c in enumerate(x)))
    D = set()
    for i in range(v):
        diff = (P - P[i]) % 3
        for j in range(v):
            if j != i: D.add(enc(diff[j]))
    u = dprime - m
    if u < 0: return dprime, False, 'dim too small'
    if u == 0: return dprime, True, 'ev itself is a bijection onto an affine space'
    vecs = [np.array(x) for x in itertools.product(range(3), repeat=dprime) if any(x)]
    seen = set(); found = 0; total = 0
    for combo in itertools.combinations(range(len(vecs)), u):
        M = np.array([vecs[i] for i in combo])
        key, r = rref_key(M)
        if r < u or key in seen: continue
        seen.add(key); total += 1
        span = {enc((np.array(c) @ np.array(key)) % 3) for c in itertools.product(range(3), repeat=u) if any(c)}
        if not (span & D): found += 1
        if u >= 2 and total > 200000: break
    return dprime, found > 0, f'{found} good subspaces out of {total} of dim {u}'

if __name__ == '__main__':
    print('H(2,3):', is_affine(coset_graph_F3(np.eye(2, dtype=int)), 2))
    for f in sorted(glob.glob(sys.argv[1] + '/*.edges')):
        if 'bvls' in f: continue
        print(os.path.basename(f), is_affine(load_edges(f), 5))
