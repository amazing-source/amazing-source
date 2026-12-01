"""Extract explicit F_3-affine coordinates for every known SRG(243,22,1,2) and verify them independently:
(i) the map is a bijection V -> F_3^5, (ii) every line {a,b,c} satisfies x_a + x_b + x_c = 0.
Also report the 'direction field': for each vertex, the 11 projective directions of its lines in PG(4,3)."""
import sys, os, glob, itertools, numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from graphs import load_edges, lines, srg_params
from f3embed import nullspace_mod3
from f3affine import rref_key

def coords(A, m=5):
    v = A.shape[0]; L = np.array(lines(A))
    X0 = np.array([[(x // 3**i) % 3 for i in range(m)] for x in range(v)])   # try the base-3 labelling first
    if verify(X0, L) == (True, True):
        return X0, L
    N = np.zeros((len(L), v), dtype=np.int64); N[np.arange(len(L))[:, None], L] = 1
    K, _ = nullspace_mod3(N)
    ones = np.ones(v, dtype=np.int64); cur = [ones]; basis = []
    for row in K:
        if rref_key(np.array(cur + [row]))[1] > rref_key(np.array(cur))[1]:
            cur.append(row); basis.append(row)
    B = np.array(basis); dp = len(B)
    # search a linear map F_3^dp -> F_3^m (full rank, m x dp) making ev injective
    rng = np.random.default_rng(1)
    for trial in range(200000):
        M = rng.integers(0, 3, size=(m, dp)) if dp > m else np.eye(m, dtype=np.int64)
        X = (M @ B % 3).T
        if len({tuple(x) for x in X}) == v:
            return X, L
    return None, L

def verify(X, L):
    v = X.shape[0]
    bij = len({tuple(x) for x in X}) == v == 3 ** X.shape[1]
    aff = all(((X[a] + X[b] + X[c]) % 3 == 0).all() for a, b, c in L)
    return bij, aff

def proj(d):
    d = d % 3; i = next(j for j in range(len(d)) if d[j]); return tuple((d * (1 if d[i] == 1 else 2)) % 3)

if __name__ == '__main__':
    outdir = sys.argv[2]; os.makedirs(outdir, exist_ok=True)
    for f in sorted(glob.glob(sys.argv[1] + '/*.edges')):
        A = load_edges(f); assert srg_params(A) == (243, 22, 1, 2)
        X, L = coords(A)
        bij, aff = verify(X, L)
        # negative control: corrupt one coordinate of one vertex -> verification must fail
        Y = X.copy(); Y[0, 0] = (Y[0, 0] + 1) % 3
        nb, na = verify(Y, L)
        dirs = {}
        for a, b, c in L:
            for x, y in ((a, b), (b, c), (a, c)):
                dirs.setdefault(x, set()).add(proj(X[y] - X[x])); dirs.setdefault(y, set()).add(proj(X[x] - X[y]))
        dsets = {frozenset(s) for s in dirs.values()}
        allsize = {len(s) for s in dirs.values()}
        name = os.path.basename(f)
        np.savetxt(os.path.join(outdir, name.replace('.edges', '.F3coords')), X, fmt='%d')
        print(f'{name:40s} bijective={bij} all {len(L)} lines affine={aff} | corrupted copy passes? {nb and na} | '
              f'directions per vertex={allsize} distinct direction sets={len(dsets)}')
