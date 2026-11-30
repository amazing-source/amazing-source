"""(1) 99-graph local structure around v: the 99 x 15 block S[:, N[v]] of the Seidel matrix is forced.
    Its rank mod 7 is a lower bound for g = dim C.
(2) Validation of 'C = red(L_r) cap red(L_s), dim C = v_p(det L_s) = v_p(det L_r)' on Petersen (p=3)
    and on the 10 srg(26,10,3,4) (p=5), where p divides r - s and not n."""
import itertools, sys, numpy as np, networkx as nx
from fractions import Fraction
def bareiss_det(M):
    M = [list(map(int, r)) for r in M]; n = len(M); sign = 1; prev = 1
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
def gram(L): return [[sum(a * b for a, b in zip(x, y)) for y in L] for x in L]
def rank_mod(M, p):
    M = [list(map(lambda x: int(x) % p, r)) for r in M]; rk = 0; cols = len(M[0])
    for c in range(cols):
        piv = next((i for i in range(rk, len(M)) if M[i][c]), None)
        if piv is None: continue
        M[rk], M[piv] = M[piv], M[rk]; inv = pow(M[rk][c], -1, p)
        M[rk] = [(x * inv) % p for x in M[rk]]
        for i in range(len(M)):
            if i != rk and M[i][c]:
                f = M[i][c]; M[i] = [(a - f * b) % p for a, b in zip(M[i], M[rk])]
        rk += 1
    return rk
# ---------- (1)
lines = range(7); pts = [(i, a) for i in lines for a in (1, 2)]
second = [((i, a), (j, b)) for i, j in itertools.combinations(lines, 2) for a in (1, 2) for b in (1, 2)]
V = ['v'] + pts + second; idx = {x: t for t, x in enumerate(V)}
def adj(u, w):
    if u == w: return None
    if 'v' in (u, w):
        o = w if u == 'v' else u
        return o in pts
    if u in pts and w in pts: return u[0] == w[0]
    if u in pts and w in second: return u in w
    if w in pts and u in second: return w in u
    return None   # second-second: not forced
cols = ['v'] + pts
B = np.zeros((99, 15), dtype=np.int64)
for r, u in enumerate(V):
    for c, w in enumerate(cols):
        if u == w: B[r, c] = 0
        else: B[r, c] = -1 if adj(u, w) else 1
print('(1) forced block S[:, N[v]] (99 x 15): rank mod 7 =', rank_mod(B.tolist(), 7), '; principal 15x15 block rank mod 7 =', rank_mod(B[:15].tolist(), 7))
# ---------- (2)
def int_kernel(Mint):
    """Z-basis of {x in Z^n : M x = 0} via column-style Hermite reduction of [M^T | I]."""
    M = [list(map(int, r)) for r in Mint]; m, n = len(M), len(M[0])
    rows = [[M[i][j] for i in range(m)] + [1 if k == j else 0 for k in range(n)] for j in range(n)]
    r = 0
    for c in range(m):
        while True:
            nz = [i for i in range(r, n) if rows[i][c]]
            if not nz: break
            i0 = min(nz, key=lambda i: abs(rows[i][c])); rows[r], rows[i0] = rows[i0], rows[r]
            done = True
            for i in range(r + 1, n):
                if rows[i][c]:
                    q = rows[i][c] // rows[r][c]; rows[i] = [a - q * b for a, b in zip(rows[i], rows[r])]
                    if rows[i][c]: done = False
            if done: break
        if any(rows[i][c] for i in range(r, n)): r += 1
    return [row[m:] for row in rows[r:]]
def vp(x, p):
    x = abs(int(x)); v = 0
    while x and x % p == 0: x //= p; v += 1
    return v
def check(A, p, r_, s_, c):
    n = len(A); I = np.eye(n, dtype=np.int64); J = np.ones((n, n), dtype=np.int64)
    Ls = int_kernel((A - s_ * I).tolist()); Lr = int_kernel((A - r_ * I).tolist())
    detS, detR = bareiss_det(gram(Ls)), bareiss_det(gram(Lr))
    theta = r_ % p
    M = (A - theta * I + c * J) % p
    g = rank_mod(M.tolist(), p)
    # C = column space of M; red(Ls) and red(Lr) spans; check C = intersection by dimensions
    rs = rank_mod(Ls, p); rr = rank_mod(Lr, p); rsum = rank_mod(Ls + Lr, p)
    inter = rs + rr - rsum
    rC_in_s = rank_mod(Ls + M.T.tolist(), p) == rs; rC_in_r = rank_mod(Lr + M.T.tolist(), p) == rr
    MM = (M @ M) % p
    return dict(rankLs=len(Ls), rankLr=len(Lr), detLs=int(detS), detLr=int(detR), g=g, vp_detLs=vp(detS, p), vp_detLr=vp(detR, p),
                dim_intersection=inter, C_in_both=rC_in_s and rC_in_r, self_orth=not MM.any())
P = nx.to_numpy_array(nx.petersen_graph(), dtype=np.int64)
print('(2) Petersen p=3:', check(P, 3, 1, -2, 1))
G = __file__.rsplit('/', 2)[0] + '/results/fourvc/g6/26-10-3-4.g6'
for t, l in enumerate(open(G)):
    A = nx.to_numpy_array(nx.from_graph6_bytes(l.strip().encode()), dtype=np.int64)
    print(f'    srg(26,10,3,4) #{t+1} p=5:', check(A, 5, 2, -3, 2))
