"""R-space dimension for random 'triangular' quadratic permutations pi of F_2^m (coordinate i shifted by a random
quadratic form in the earlier coordinates), conjugated by random invertible linear maps.
R-space = {R : y -> <Ry, pi(y)> affine}; its dimension is the rank of the forced involutions (x,y)->(x+Ry,y) of
the Maiorana-McFarland function <x,pi(y)> + g(y)."""
import sys, random, itertools, numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from rspace import anf_degree_and_rspace
def rand_inv(m, rng):
    while True:
        M = [rng.randrange(1, 1 << m) for _ in range(m)]
        span = {0}; ok = True
        for c in M:
            if c in span: ok = False; break
            span |= {s ^ c for s in span}
        if ok: return M
def app(M, v):
    r = 0
    for i, c in enumerate(M):
        if v >> i & 1: r ^= c
    return r
def tri(m, rng):
    qs = []
    for i in range(m):
        pairs = [(a, b) for a, b in itertools.combinations(range(i), 2)]
        qs.append([p for p in pairs if rng.random() < 0.5])
    def pi(y):
        out = 0
        for i in range(m):
            bit = (y >> i) & 1
            for a, b in qs[i]: bit ^= ((y >> a) & 1) & ((y >> b) & 1)
            out |= bit << i
        return out
    return pi
rng = random.Random(1)
for m in (5, 6, 7, 8):
    dims = []
    for t in range(6):
        L1, L2 = rand_inv(m, rng), rand_inv(m, rng); p = tri(m, rng)
        pi = [app(L1, p(app(L2, y))) for y in range(1 << m)]
        assert sorted(pi) == list(range(1 << m))
        dims.append(anf_degree_and_rspace(pi, m))
    print(f'm={m}: R-space dimensions over 6 random triangular quadratic permutations: {dims}', flush=True)
