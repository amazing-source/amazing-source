"""Generic Witt-reduced residual solver: vectors z_i in F_p^m (form D) with z_i.z_i = norms[i],
z_i.z_j + P_ij in {1, -1}; degrees: #{j : z_i.z_j + P_ij = -1} == deg[i]."""
import itertools, numpy as np
def rank_mod(M, p):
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
def kernel_basis(B, p, m):
    """Basis of {y : B y = 0} (standard dot product); z is in span(B) iff z.y = 0 for all of them."""
    M = [list(map(int, r)) for r in (np.array(B) % p)]; rows = len(M); piv = []; r = 0
    for c in range(m):
        pv = next((i for i in range(r, rows) if M[i][c]), None)
        if pv is None: continue
        M[r], M[pv] = M[pv], M[r]; inv = pow(M[r][c], -1, p); M[r] = [(v * inv) % p for v in M[r]]
        for i in range(rows):
            if i != r and M[i][c]:
                f = M[i][c]; M[i] = [(a - f * b) % p for a, b in zip(M[i], M[r])]
        piv.append(c); r += 1
        if r == rows: break
    out = []
    for fcol in [c for c in range(m) if c not in piv]:
        y = [0] * m; y[fcol] = 1
        for i, c in enumerate(piv): y[c] = (-M[i][fcol]) % p
        out.append(y)
    return np.array(out, dtype=np.int64).reshape(-1, m)
def solve(P, norms, deg, m, p, D, limit=10**6, extra_upper=None):
    n2 = len(P); allv = np.array(list(itertools.product(range(p), repeat=m)), dtype=np.int64)
    nr = ((allv @ D) * allv).sum(axis=1) % p
    need = sorted(set(int(x) % p for x in norms)); keep = np.isin(nr, need)
    V = allv[keep]; nV = nr[keep]; VD = (V @ D) % p; K = len(V)
    assign = [-1] * n2; nodes = [0]; Adj = np.zeros((n2, n2), dtype=np.int64)
    def reps(cands):
        placed = [assign[t] for t in range(n2) if assign[t] >= 0]
        if not placed: 
            out = {}
            for c in cands: out.setdefault((int(nV[c]), bool(V[c].any())), c)
            return list(out.values())
        B = V[placed]; r = rank_mod(B, p)
        pr = (V[cands] @ D @ B.T) % p; Kb = kernel_basis(B, p, m)
        ins = np.ones(len(cands), dtype=bool) if len(Kb) == 0 else ~((V[cands] @ Kb.T) % p).any(axis=1)
        out = {}
        for t, c in enumerate(cands):
            key = (pr[t].tobytes(), True, V[c].tobytes()) if ins[t] else (pr[t].tobytes(), False)
            out.setdefault(key, c)
        return list(out.values())
    def rec(dom):
        nodes[0] += 1
        if nodes[0] > limit: raise TimeoutError
        free = [t for t in range(n2) if assign[t] < 0]
        if not free: return all(Adj[i].sum() == deg[i] for i in range(n2))
        i = min(free, key=lambda t: dom[t].sum())
        for c in reps(list(np.nonzero(dom[i])[0])):
            prods = (VD[c] @ V.T) % p
            newadj = [t for t in range(n2) if assign[t] >= 0 and (prods[assign[t]] + P[i, t]) % p == p - 1]
            assign[i] = c
            for t in newadj: Adj[i, t] = Adj[t, i] = 1
            good = Adj[i].sum() <= deg[i] and all(Adj[t].sum() <= deg[t] for t in newadj)
            if good:
                nd = [d.copy() for d in dom]
                for t in free:
                    if t != i:
                        vals = (prods + P[i, t]) % p
                        nd[t] &= ((vals == 1) | (vals == p - 1))
                        if not nd[t].any(): good = False; break
            if good and rec(nd): return True
            for t in newadj: Adj[i, t] = Adj[t, i] = 0
            assign[i] = -1
        return False
    dom = [(nV == (norms[i] % p)) for i in range(n2)]
    try: return rec(dom), nodes[0]
    except TimeoutError: return None, nodes[0]
