"""CODE99.md Theorem 4.3.  Witt-reduced exact search for the residual configuration (dim C = 14 + m).
At each branching vertex, candidates are reduced to one representative per orbit of the stabiliser of the
already placed vectors: if their span S0 is non-degenerate, z = w0 + u with w0 fixed by the products and
u in S0-perp; orbits <-> (products, u = 0 or u != 0).  Degenerate spans: no reduction (still exact).
Exact local counts E1/E2 checked as upper bounds during search and exactly at leaves."""
import itertools, sys, time, numpy as np
exec(open(__file__.rsplit('/', 1)[0] + '/code99_local.py').read().split("byshare = {}")[0])
p = 7; m = int(sys.argv[1]); dsel = sys.argv[2]; limit = int(sys.argv[3])
D = np.eye(m, dtype=np.int64)
if dsel == 'nonsq': D[-1, -1] = 3
W2 = second; n2 = len(W2)
Pm = np.array([[int(alpha[a] @ T[b]) % p if a != b else 2 for b in W2] for a in W2])
allv = np.array(list(itertools.product(range(p), repeat=m)), dtype=np.int64)
N5 = allv[((allv @ D) * allv).sum(axis=1) % p == 5]; K = len(N5); N5D = (N5 @ D) % p
X = {x: [i for i, w in enumerate(W2) if x in w] for x in pts}
other = {x: (x[0], 3 - x[1]) for x in pts}
target = {(x, j): (1 if x in w else 2 - (1 if other[x] in w else 0)) for x in pts for j, w in enumerate(W2)}
inX = np.zeros((len(pts), n2), dtype=bool)
for a, x in enumerate(pts): inX[a, X[x]] = True
tgt = np.array([[target[(x, j)] for j in range(n2)] for x in pts])
def rank_mod(M):
    M = [list(map(int, r)) for r in (np.array(M) % p)]; rk = 0
    if not M: return 0
    for c in range(len(M[0])):
        pv = next((i for i in range(rk, len(M)) if M[i][c]), None)
        if pv is None: continue
        M[rk], M[pv] = M[pv], M[rk]; inv = pow(M[rk][c], -1, p); M[rk] = [(v * inv) % p for v in M[rk]]
        for i in range(len(M)):
            if i != rk and M[i][c]:
                f = M[i][c]; M[i] = [(a - f * b) % p for a, b in zip(M[i], M[rk])]
        rk += 1
    return rk
assign = [-1] * n2; nodes = [0]
Adj = np.zeros((n2, n2), dtype=np.int64)          # adjacency among assigned
def leaf_ok():
    if not all(Adj[i].sum() == 12 for i in range(n2)): return False
    cnt = (inX.astype(np.int64) @ Adj)            # cnt[a, j] = # neighbours of j in X_a
    cnt = cnt - (inX & (np.eye(n2, dtype=bool)[None, :, :].any(axis=1) if False else False))
    return bool((cnt == tgt).all())
def orbit_reps(i, cand_idx):
    placed = [assign[t] for t in range(n2) if assign[t] >= 0]
    if not placed: return cand_idx[:1]
    B = N5[placed]; Gm = (B @ D @ B.T) % p
    r = rank_mod(B.tolist())
    if rank_mod(Gm.tolist()) != r:            # degenerate span: no reduction
        return cand_idx
    # products with placed vectors identify w0; u = z - w0; u = 0 iff z in span(B)
    prods = (N5[cand_idx] @ D @ B.T) % p
    inspan = np.array([rank_mod(np.vstack([B, N5[c]]).tolist()) == r for c in cand_idx])
    reps = {}
    for t, c in enumerate(cand_idx):
        key = (prods[t].tobytes(), bool(inspan[t]))
        if key not in reps: reps[key] = c
    return list(reps.values())
def rec(dom):
    nodes[0] += 1
    if nodes[0] > limit: raise TimeoutError
    free = [t for t in range(n2) if assign[t] < 0]
    if not free: return leaf_ok()
    i = min(free, key=lambda t: dom[t].sum())
    for c in orbit_reps(i, list(np.nonzero(dom[i])[0])):
        prods = (N5D[c] @ N5.T) % p
        newadj = [t for t in range(n2) if assign[t] >= 0 and t != i and (prods[assign[t]] + Pm[i, t]) % p == 6]
        assign[i] = c
        for t in newadj: Adj[i, t] = Adj[t, i] = 1
        good = Adj[i].sum() <= 12 and all(Adj[t].sum() <= 12 for t in newadj)
        if good:
            cnt = inX.astype(np.int64) @ Adj[:, [i] + newadj]
            good = bool((cnt <= tgt[:, [i] + newadj]).all())
        if good:
            nd = [d.copy() for d in dom]
            for t in free:
                if t != i:
                    vals = (prods + Pm[i, t]) % p
                    nd[t] &= (vals == 1) | (vals == 6)
                    if not nd[t].any(): good = False; break
            if good and rec(nd): return True
        for t in newadj: Adj[i, t] = Adj[t, i] = 0
        assign[i] = -1
    return False
t0 = time.time(); dom = [np.ones(K, dtype=bool) for _ in range(n2)]
try:
    r = rec(dom); print(f'm={m} {dsel}: K={K}:', 'SOLUTION' if r else 'no solution', 'nodes', nodes[0], f'{time.time()-t0:.0f}s', flush=True)
except TimeoutError:
    print(f'm={m} {dsel}: node limit', nodes[0], f'{time.time()-t0:.0f}s', flush=True)
