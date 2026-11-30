"""R-space of a vectorial function pi: F_2^m -> F_2^m:  {R in M_m(F_2) : y -> <Ry, pi(y)> is affine}.
Its dimension = rank of the forced involutions (x,y) -> (x+Ry, y) of the MM bent function <x,pi(y)>+g(y).
Also: is pi a permutation, its algebraic degree.  Tests Gold maps and x^3 + Tr(x^9) over F_2^m."""
import itertools, numpy as np, sys
def field(m, poly):
    def mul(a, b):
        r = 0
        for i in range(m):
            if b >> i & 1: r ^= a << i
        for i in range(2 * m - 2, m - 1, -1):
            if r >> i & 1: r ^= poly << (i - m)
        return r
    return mul
def pw(mul, a, e):
    r = 1
    while e:
        if e & 1: r = mul(r, a)
        a = mul(a, a); e >>= 1
    return r
def tr(mul, a, m):
    s, t = 0, a
    for _ in range(m): s ^= t; t = mul(t, t)
    return s & 1
def anf_degree_and_rspace(pi, m):
    N = 1 << m
    # for each R (as m*m bits), y -> <Ry, pi(y)> ; affine iff all second derivatives vanish.
    # Linear in R: build the map R -> truth table of <Ry,pi(y)>, then require the Moebius coefficients of degree >= 2 to vanish.
    cols = []
    for i in range(m):
        for j in range(m):
            # R = E_ij : (Ry)_i = y_j ; <Ry, pi(y)> = y_j * pi(y)_i
            tt = np.array([((y >> j) & 1) & ((pi[y] >> i) & 1) for y in range(N)], dtype=np.uint8)
            # Moebius transform
            a = tt.copy(); h = 1
            while h < N:
                a = a.reshape(-1, 2 * h); a[:, h:] ^= a[:, :h]; a = a.reshape(-1); h *= 2
            high = np.array([bin(u).count('1') >= 2 for u in range(N)])
            cols.append(a[high])
    M = np.array(cols, dtype=np.uint8).T   # rows: high monomials, cols: the m*m entries of R
    # rank over F_2
    M = M.copy(); r = 0; rows, ncol = M.shape
    for c in range(ncol):
        piv = next((i for i in range(r, rows) if M[i, c]), None)
        if piv is None: continue
        M[[r, piv]] = M[[piv, r]]
        for i in range(rows):
            if i != r and M[i, c]: M[i] ^= M[r]
        r += 1
    return ncol - r
for m, poly in ((5, 0b100101), (7, 0b10000011)):
    mul = field(m, poly); N = 1 << m
    cands = {'x^3': [pw(mul, y, 3) for y in range(N)], 'x^5': [pw(mul, y, 5) for y in range(N)]}
    cands['x^3+Tr(x^9)'] = [pw(mul, y, 3) ^ tr(mul, pw(mul, y, 9), m) for y in range(N)]
    cands['x^3+Tr(x^5)x'] = [pw(mul, y, 3) ^ (y if tr(mul, pw(mul, y, 5), m) else 0) for y in range(N)]
    for name, pi in cands.items():
        perm = sorted(pi) == list(range(N))
        print(f'm={m} {name}: permutation {perm}, R-space dimension {anf_degree_and_rspace(pi, m)}', flush=True)
