"""CODE99.md section 4.  Finite-geometry model of a 99-graph over F_7: vertex vectors y_v (isotropic, products S_uv = -1/+1).
Around a vertex v the 15 local vectors (v and its 14 neighbours) have a forced Gram matrix of rank 14.
Each second-layer vertex w has forced products t_w with them.  Write y_w = w0 + w1 with w0 in the local
span W and w1 in W-perp.  Then w0.w0 and w0.w0' are forced; g = 14 would force w1 = 0."""
import itertools, numpy as np
from collections import Counter
p = 7
def solve_mod(G, t, p):
    n = len(G); M = [list(map(int, G[i])) + [int(t[i])] for i in range(n)]; piv_cols = []; r = 0
    for c in range(n):
        pv = next((i for i in range(r, n) if M[i][c] % p), None)
        if pv is None: continue
        M[r], M[pv] = M[pv], M[r]; inv = pow(M[r][c] % p, -1, p); M[r] = [(x * inv) % p for x in M[r]]
        for i in range(n):
            if i != r and M[i][c] % p:
                f = M[i][c]; M[i] = [(a - f * b) % p for a, b in zip(M[i], M[r])]
        piv_cols.append(c); r += 1
    for i in range(r, n):
        if M[i][n] % p: return None
    x = [0] * n
    for i, c in enumerate(piv_cols): x[c] = M[i][n]
    return np.array(x, dtype=np.int64)
lines = range(7); pts = [(i, a) for i in lines for a in (1, 2)]
second = [((i, a), (j, b)) for i, j in itertools.combinations(lines, 2) for a in (1, 2) for b in (1, 2)]
loc = ['v'] + pts
def S(u, w):
    if u == w: return 0
    if 'v' in (u, w):
        o = w if u == 'v' else u
        return -1 if o in pts else 1
    if u in pts and w in pts: return -1 if u[0] == w[0] else 1
    if u in pts: return -1 if u in w else 1
    if w in pts: return -1 if w in u else 1
    raise ValueError
G = np.array([[S(a, b) for b in loc] for a in loc], dtype=np.int64) % p
# kernel of G
def kernel_mod(M, p):
    M = [list(map(int, r)) for r in M]; rows, cols = len(M), len(M[0]); piv = []; r = 0
    for c in range(cols):
        pv = next((i for i in range(r, rows) if M[i][c] % p), None)
        if pv is None: continue
        M[r], M[pv] = M[pv], M[r]; inv = pow(M[r][c], -1, p); M[r] = [(x * inv) % p for x in M[r]]
        for i in range(rows):
            if i != r and M[i][c]:
                f = M[i][c]; M[i] = [(a - f * b) % p for a, b in zip(M[i], M[r])]
        piv.append(c); r += 1
    free = [c for c in range(cols) if c not in piv]; out = []
    for fcol in free:
        x = [0] * cols; x[fcol] = 1
        for i, c in enumerate(piv): x[c] = (-M[i][fcol]) % p
        out.append(np.array(x, dtype=np.int64))
    return out
ker = kernel_mod(G, p)
print('local Gram: rank', 15 - len(ker), '; kernel vector', ker[0].tolist())
T = {w: np.array([S(w, a) for a in loc], dtype=np.int64) % p for w in second}
bad = [w for w in second if int(ker[0] @ T[w]) % p]
print('second-layer vertices with lambda.t_w != 0 (would make the 15 local vectors independent):', len(bad))
alpha = {w: solve_mod(G, T[w], p) for w in second}
Nw = Counter(int(alpha[w] @ T[w]) % p for w in second)
print('norms w0.w0 (mod 7) over the 84 second-layer vertices:', dict(Nw))
P = {}
for w, w2 in itertools.combinations(second, 2): P[(w, w2)] = int(alpha[w] @ T[w2]) % p
def shared(w, w2): return len(set(w) & set(w2))
byshare = {}
for (w, w2), val in P.items():
    byshare.setdefault(shared(w, w2), Counter())[val] += 1
print('forced products w0.w0\' by number of shared first-layer points:', {k: dict(v) for k, v in byshare.items()})

if __name__ == '__main__':
    NG = np.array([[S(a, b) for b in pts] for a in pts], dtype=np.int64)
    d = 1
    M = [list(map(int, r)) for r in NG]
    # exact integer determinant of the 14 x 14 neighbour Gram
    def bareiss(M):
        M = [r[:] for r in M]; n = len(M); sign = 1; prev = 1
        for k in range(n - 1):
            if M[k][k] == 0:
                sw = next((i for i in range(k + 1, n) if M[i][k]), None)
                if sw is None: return 0
                M[k], M[sw] = M[sw], M[k]; sign = -sign
            for i in range(k + 1, n):
                for j in range(k + 1, n):
                    M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
            prev = M[k][k]
        return sign * M[n - 1][n - 1]
    dt = bareiss(M)
    print('neighbour Gram determinant:', dt, '= mod 7', dt % 7, '(square)' if pow(dt % 7, 3, 7) == 1 else '(non-square)')
