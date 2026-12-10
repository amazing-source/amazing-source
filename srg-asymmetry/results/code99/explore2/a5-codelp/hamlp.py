"""Exact Hamming-weight Delsarte/MacWilliams LP over GF(q), q=p prime."""
from math import comb
from flint import fmpq, fmpz
from xsimplex import feasible as exact_feasible
from hybrid import solve_hybrid

def kraw(q, n):
    K = [[0]*(n+1) for _ in range(n+1)]  # K[j][w]
    for j in range(n+1):
        for w in range(n+1):
            K[j][w] = sum((-1)**s * (q-1)**(j-s) * comb(w, s) * comb(n-w, j-s) for s in range(0, j+1))
    return K

def build_and_solve(q, n, g, LA=None, LB=None, couple=True, only_wt_mult=None, verbose=False, Kcache={}, exact=False):
    """LA, LB: dict weight->lower bound on A_w (code) / B_j (dual).  couple: B_j >= A_j (C subset C^perp).
    only_wt_mult: if given (m), A_w=0 unless m | w (e.g. 3 for self-orth ternary)."""
    key = (q, n)
    if key not in Kcache: Kcache[key] = kraw(q, n)
    K = Kcache[key]
    LA = dict(LA or {}); LB = dict(LB or {})
    Q = q**g
    L = [0]*(n+1); L[0] = 1
    for w, v in LA.items(): L[w] = max(L[w], v)
    # variables y_w, w in 1..n allowed
    allowed = [w for w in range(1, n+1) if (only_wt_mult is None or w % only_wt_mult == 0)]
    for w in range(1, n+1):
        if w not in allowed and L[w] > 0: return 'infeasible', 'forced weight not allowed', 0
    Tot = Q - sum(L)
    if Tot < 0: return 'infeasible', 'lower bounds exceed |C|', 0
    nv = len(allowed); idx = {w: i for i, w in enumerate(allowed)}
    E = [[1]*nv]; e = [Tot]
    G = []; h = []
    for j in range(1, n+1):
        # sum_w K[j][w] A_w >= Q*(LB_j) ; with A = L + y ; optionally minus Q*A_j
        row = [0]*nv
        const = sum(K[j][w]*L[w] for w in range(n+1))
        for w in allowed: row[idx[w]] += K[j][w]
        rhs = Q*LB.get(j, 0) - const
        if couple:
            if j in idx: row[idx[j]] -= Q
            rhs += Q*L[j]
        G.append(row); h.append(rhs)
    # B_0 = 1 automatic. Also total of B must equal q^(n-g): automatic from MacWilliams.
    if exact: return exact_feasible(E, e, G, h, verbose=verbose)
    return solve_hybrid(E, e, G, h, verbose=verbose)
