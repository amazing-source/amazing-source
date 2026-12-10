"""Symmetrised (classes {0},{+-1},{+-2},{+-3}) weight enumerator over GF(7) and its MacWilliams transform."""
import numpy as np
q = 7
cosv = lambda k: 2*np.cos(2*np.pi*k/q)
# s[j][k] = sum_{a in class k} zeta^{a*b_j}, b_j = rep of class j (b_0 = 0)
S = np.zeros((4, 4))
for j in range(4):
    for k in range(4):
        S[j, k] = 1.0 if k == 0 else (2.0 if j == 0 else cosv(j*k))
S[:, 0] = 1.0

def transform_poly(m3, n):
    m = (n-sum(m3),)+tuple(m3)
    """coefficients (as dense array P[a1,a2,a3], a0 = n - sum) of prod_j L_j^{m_j}, L_j = sum_k S[j,k] X_k.
    Entry = K_m(c) with c=(a1,a2,a3): sum over x of composition m of zeta^{<x,c0>}... NOTE: indexed by the
    *code* composition c: this is coef_c in prod_j L_j^{m_j}; by symmetry T(m,c)=N_m*coef_m(c)=N_c*coef_c(m)."""
    P = np.zeros((n+1, n+1, n+1)); P[0, 0, 0] = 1.0; d = 0
    for j in range(4):
        for _ in range(m[j]):
            d += 1
            Q = S[j, 0]*P
            Q[1:, :, :] += S[j, 1]*P[:-1, :, :]
            Q[:, 1:, :] += S[j, 2]*P[:, :-1, :]
            Q[:, :, 1:] += S[j, 3]*P[:, :, :-1]
            P = Q
    return P

from math import factorial
def Nn(c3, n):
    c = (n-sum(c3),)+tuple(c3)
    r = factorial(n)
    for x in c: r //= factorial(x)
    return r * 2**sum(c3)

def enum_of(words, n):
    from collections import Counter
    c = Counter()
    for w in words:
        cl = [0]*4
        for x in w: cl[min(x % q, q-(x % q)) if x % q else 0] += 1
        c[(cl[1], cl[2], cl[3])] += 1
    return c

if __name__ == '__main__':
    import itertools, random
    random.seed(3)
    n = 8
    # random self-orthogonal code of dim 3 in GF(7)^8 (isotropic vectors, greedy)
    def dot(u, v): return sum(a*b for a, b in zip(u, v)) % q
    gens = []
    while len(gens) < 3:
        v = tuple(random.randrange(q) for _ in range(n))
        if dot(v, v) == 0 and all(dot(v, w) == 0 for w in gens) and any(v):
            # independent?
            ws = set(); 
            span = {tuple([0]*n)}
            for gv in gens:
                span = {tuple((a+t*b) % q for a, b in zip(s, gv)) for s in span for t in range(q)}
            if v not in span: gens.append(v)
    code = {tuple([0]*n)}
    for gv in gens: code = {tuple((a+t*b) % q for a, b in zip(s, gv)) for s in code for t in range(q)}
    dual = [x for x in itertools.product(range(q), repeat=n) if all(dot(x, gv) == 0 for gv in gens)]
    A = enum_of(code, n); B = enum_of(dual, n)
    print('|C|', len(code), '|C^perp|', len(dual))
    maxerr = 0
    for m in B:
        P = transform_poly(m, n)
        val = sum(cnt*Nn(m, n)/Nn(c, n)*P[c] for c, cnt in A.items())/len(code)
        maxerr = max(maxerr, abs(val-B[m]))
    # compositions of dual absent from B must give 0
    from itertools import product
    for m in product(range(n+1), repeat=3):
        if sum(m) <= n and m not in B:
            P = transform_poly(m, n); val = sum(cnt*Nn(m, n)/Nn(c, n)*P[c] for c, cnt in A.items())/len(code)
            maxerr = max(maxerr, abs(val))
    print('max |MacWilliams(A) - B| =', maxerr)
    # direction check: coef_c(m) vs symmetric identity
