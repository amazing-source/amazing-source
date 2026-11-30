"""Memory-lean Witt-reduced search with the extra exact constraint E3 (lambda = 1, mu = 2 for pairs of
second-layer vertices, counting shared label points plus common second-layer neighbours)."""
import itertools, sys, time, numpy as np
exec(open(__file__.rsplit('/', 1)[0] + '/code99_local.py').read().split("byshare = {}")[0])
p = 7; m = int(sys.argv[1]); dsel = sys.argv[2]; limit = int(sys.argv[3])
D = np.eye(m, dtype=np.int64)
if dsel == 'nonsq': D[-1, -1] = 3
W2 = second; n2 = len(W2)
Pm = np.array([[int(alpha[a] @ T[b]) % p if a != b else 2 for b in W2] for a in W2])
chunks = []
for first in itertools.product(range(p), repeat=min(m, 3)):
    rest = np.array(list(itertools.product(range(p), repeat=m - len(first))), dtype=np.int64) if m > len(first) else np.zeros((1, 0), dtype=np.int64)
    blk = np.hstack([np.tile(np.array(first, dtype=np.int64), (len(rest), 1)), rest])
    nr = ((blk @ D) * blk).sum(axis=1) % p
    chunks.append(blk[nr == 5].astype(np.int8))
V = np.vstack(chunks); K = len(V); VD = ((V.astype(np.int64) @ D) % p).astype(np.int8)
print(f'm={m} {dsel}: {K} vectors of norm 5', flush=True)
X = {x: [i for i, w in enumerate(W2) if x in w] for x in pts}
other = {x: (x[0], 3 - x[1]) for x in pts}
inX = np.zeros((len(pts), n2), dtype=np.int64)
for a, x in enumerate(pts): inX[a, X[x]] = 1
tgt = np.array([[1 if x in w else 2 - (1 if other[x] in w else 0) for w in W2] for x in pts])
def rank_mod(M):
    M = [list(map(int, r)) for r in (np.array(M, dtype=np.int64) % p)]; rk = 0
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
def inv_mod(Mx):
    n = len(Mx); A = [list(map(int, r)) + [1 if i == j else 0 for j in range(n)] for i, r in enumerate(np.array(Mx) % p)]
    for c in range(n):
        pv = next(i for i in range(c, n) if A[i][c] % p); A[c], A[pv] = A[pv], A[c]
        iv = pow(A[c][c], -1, p); A[c] = [(v * iv) % p for v in A[c]]
        for i in range(n):
            if i != c and A[i][c]:
                f = A[i][c]; A[i] = [(a - f * b) % p for a, b in zip(A[i], A[c])]
    return np.array([r[n:] for r in A], dtype=np.int64)
assign = [-1] * n2; nodes = [0]; Adj = np.zeros((n2, n2), dtype=np.int64)
SH = np.array([[len(set(a) & set(b)) if a != b else 0 for b in W2] for a in W2], dtype=np.int64)
def e3_ok(i, newadj):
    placed = [t for t in range(n2) if assign[t] >= 0 and t != i]
    if not placed: return True
    Ai = Adj[i]
    for t in placed:
        cn = SH[i, t] + int((Ai * Adj[t]).sum())
        if cn > (1 if Adj[i, t] else 2): return False
    for a in range(len(newadj)):
        for b in range(a + 1, len(newadj)):
            t, t2 = newadj[a], newadj[b]
            cn = SH[t, t2] + int((Adj[t] * Adj[t2]).sum())
            if cn > (1 if Adj[t, t2] else 2): return False
    return True
def reps(cands):
    placed = [assign[t] for t in range(n2) if assign[t] >= 0]
    if not placed: return cands[:1]
    Bfull = V[placed].astype(np.int64); basis = []
    for row in Bfull:
        if rank_mod(basis + [row.tolist()]) > len(basis): basis.append(row.tolist())
    B = np.array(basis, dtype=np.int64); GB = (B @ D @ B.T) % p
    if rank_mod(GB) != len(B): return cands
    C = V[cands].astype(np.int64); prods = (C @ D @ Bfull.T) % p
    if len(B) == m:
        inspan = np.ones(len(cands), dtype=bool)
    else:
        coeff = ((C @ D @ B.T) % p) @ inv_mod(GB) % p
        inspan = ~(((coeff @ B) - C) % p).any(axis=1)
    keys = {}
    for t in range(len(cands)):
        k = (prods[t].tobytes(), bool(inspan[t]))
        if k not in keys: keys[k] = cands[t]
    return np.array(list(keys.values()), dtype=np.int64)
def rec(dom):
    nodes[0] += 1
    if nodes[0] > limit: raise TimeoutError
    free = [t for t in range(n2) if assign[t] < 0]
    if not free:
        if not (all(Adj[i].sum() == 12 for i in range(n2)) and bool(((inX @ Adj) == tgt).all())): return False
        CN = SH + Adj @ Adj
        return bool(all(CN[a, b] == (1 if Adj[a, b] else 2) for a in range(n2) for b in range(n2) if a != b))
    i = min(free, key=lambda t: len(dom[t]))
    for c in reps(dom[i]):
        zc = VD[c].astype(np.int64)
        newadj = [t for t in range(n2) if assign[t] >= 0 and (int(V[assign[t]].astype(np.int64) @ zc) + Pm[i, t]) % p == 6]
        assign[i] = c
        for t in newadj: Adj[i, t] = Adj[t, i] = 1
        good = Adj[i].sum() <= 12 and all(Adj[t].sum() <= 12 for t in newadj)
        if good:
            cols = [i] + newadj
            good = bool(((inX @ Adj[:, cols]) <= tgt[:, cols]).all()) and e3_ok(i, newadj)
        nd = {}
        if good:
            for t in free:
                if t == i: continue
                vals = (V[dom[t]].astype(np.int64) @ zc + Pm[i, t]) % p
                keep = dom[t][(vals == 1) | (vals == 6)]
                if len(keep) == 0: good = False; break
                nd[t] = keep
        if good:
            nd2 = {t: (nd[t] if t in nd else dom[t]) for t in range(n2)}
            if rec(nd2): return True
        for t in newadj: Adj[i, t] = Adj[t, i] = 0
        assign[i] = -1
    return False
t0 = time.time(); dom = {t: np.arange(K, dtype=np.int64) for t in range(n2)}
try:
    r = rec(dom); print(f'm={m} {dsel}:', 'SOLUTION' if r else 'no solution', 'nodes', nodes[0], f'{time.time()-t0:.0f}s', flush=True)
except TimeoutError:
    print(f'm={m} {dsel}: node limit', nodes[0], f'{time.time()-t0:.0f}s', flush=True)
