"""p-adic (odd p) Jordan decomposition of an integer Gram matrix: returns {valuation: (rank, class of det of unit parts)}.
class = +1 / -1 Legendre symbol (mod p squares) of the product of unit parts of the diagonal entries."""
K = 120
def vp(x, p, M):
    x %= M
    if x == 0: return 10**9
    v = 0
    while x % p == 0: x //= p; v += 1
    return v
def legendre(u, p):
    u %= p
    return 1 if pow(u, (p - 1) // 2, p) == 1 else -1
def jordan(G, p):
    n = len(G); M = p ** K
    G = [[x % M for x in r] for r in G]
    idx = list(range(n)); out = {}
    act = list(range(n))
    while act:
        best = None
        for i in act:
            v = vp(G[i][i], p, M)
            if best is None or v < best[0]: best = (v, i, i)
        vo = None
        for i in act:
            for j in act:
                if i < j:
                    v = vp(G[i][j], p, M)
                    if vo is None or v < vo[0]: vo = (v, i, j)
        if best[0] >= 10**9 and (vo is None or vo[0] >= 10**9): break
        if vo is not None and vo[0] < best[0]:
            _, i, j = vo   # e_i <- e_i + e_j
            for t in range(n): G[i][t] = (G[i][t] + G[j][t]) % M
            for t in range(n): G[t][i] = (G[t][i] + G[t][j]) % M
            best = (vp(G[i][i], p, M), i, i)
        k, pv, _ = best
        d = G[pv][pv]; u = (d // p**k) % M; ui = pow(u, -1, M)
        out.setdefault(k, [0, 1]); out[k][0] += 1; out[k][1] *= legendre(u, p)
        rest = [t for t in act if t != pv]
        col = {t: G[t][pv] for t in rest}
        for t in rest:
            ct = (col[t] // p**k) % M if col[t] % p**k == 0 else None
            assert ct is not None or col[t] == 0
            ct = ct or 0
            f = (ct * ui) % M   # G[t][pv]/d
            for s_ in rest:
                G[t][s_] = (G[t][s_] - f * col[s_]) % M
        for t in rest: G[t][pv] = 0; G[pv][t] = 0
        G[pv][pv] = 0
        act = rest
    return {k: tuple(v) for k, v in out.items()}
