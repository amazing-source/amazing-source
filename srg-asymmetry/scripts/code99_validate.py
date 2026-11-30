"""Validation of scripts/witt_solver.py on srg(26,10,3,4) at p = 5 (CODE99.md Theorem 4.3)."""
import sys, numpy as np, networkx as nx
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from witt_solver import solve, rank_mod
def solve_mod(G, t, p):
    n = len(G); M = [list(map(int, G[i])) + [int(t[i])] for i in range(n)]; piv = []; r = 0
    for c in range(n):
        pv = next((i for i in range(r, n) if M[i][c] % p), None)
        if pv is None: continue
        M[r], M[pv] = M[pv], M[r]; inv = pow(M[r][c] % p, -1, p); M[r] = [(x * inv) % p for x in M[r]]
        for i in range(n):
            if i != r and M[i][c] % p:
                f = M[i][c]; M[i] = [(a - f * b) % p for a, b in zip(M[i], M[r])]
        piv.append(c); r += 1
    if any(M[i][n] % p for i in range(r, n)): return None
    x = [0] * n
    for i, c in enumerate(piv): x[c] = M[i][n]
    return np.array(x, dtype=np.int64)
def prep(A, p, m_target):
    n = len(A); Ssd = (np.ones((n, n), dtype=np.int64) - np.eye(n, dtype=np.int64) - 2 * A) % p
    g = rank_mod(Ssd, p); L = [0, 1]
    for u in range(2, n):
        if len(L) >= g - m_target: break
        cand = L + [u]
        if rank_mod(Ssd[np.ix_(cand, cand)], p) == len(cand): L = cand
    if len(L) != g - m_target: return None
    O = [u for u in range(n) if u not in L]; GL = Ssd[np.ix_(L, L)]
    al = {w: solve_mod(GL, Ssd[L, w], p) for w in O}
    P = np.array([[int(al[a] @ Ssd[L, b]) % p for b in O] for a in O])
    norms = [int(-P[i, i]) % p for i in range(len(O))]
    deg = [int(sum(A[a, b] for b in O if b != a)) for a in O]
    return P, norms, deg, rank_mod((Ssd[np.ix_(O, O)] - P) % p, p)
p = 5
for t, l in enumerate(open(__file__.rsplit('/', 2)[0] + '/results/fourvc/g6/26-10-3-4.g6')):
    if t > 7: break
    A = nx.to_numpy_array(nx.from_graph6_bytes(l.strip().encode()), dtype=np.int64)
    for mt in (2, 3):
        r = prep(A, p, mt)
        if r is None: continue
        P, norms, deg, m = r
        out = {}
        for D in (np.eye(m, dtype=np.int64), np.diag([1] * (m - 1) + [2])):
            out[tuple(int(x) for x in np.diag(D))] = solve(P, norms, deg, m, p, D, limit=200000)
        Dm = np.eye(m - 1, dtype=np.int64); out['m-1'] = solve(P, norms, deg, m - 1, p, Dm, limit=200000)
        Dm2 = np.diag([1] * (m - 2) + [2]); out['m-1 nonsq'] = solve(P, norms, deg, m - 1, p, Dm2, limit=200000)
        print(f'#{t+1} m={m}:', out, flush=True)
