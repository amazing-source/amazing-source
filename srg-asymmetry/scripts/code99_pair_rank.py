"""Lower bound for g from N[v] u N[u], u = x_(0,1) adjacent to v.  The only unknown in the Gram matrix of
these 27 vertices is the perfect matching of the 12 second-layer neighbours of u into the 6 lines through u."""
import itertools, numpy as np
from collections import Counter
exec(open(__file__.rsplit('/', 1)[0] + '/code99_local.py').read().split("G = np.array")[0])
p = 7
u = (0, 1)
Xu = [w for w in second if u in w]                     # 12 vertices
base = ['v'] + pts + Xu                                # 27 vertices
def gram(matching):
    partner = {}
    for a, b in matching: partner[a] = b; partner[b] = a
    n = len(base); M = np.zeros((n, n), dtype=np.int64)
    for i, a in enumerate(base):
        for j, b in enumerate(base):
            if i == j: continue
            if a in Xu and b in Xu: M[i, j] = -1 if partner[a] == b else 1
            else: M[i, j] = S(a, b)
    return M % p
def rank_mod(M):
    M = [list(map(int, r)) for r in M]; rk = 0
    for c in range(len(M[0])):
        pv = next((i for i in range(rk, len(M)) if M[i][c]), None)
        if pv is None: continue
        M[rk], M[pv] = M[pv], M[rk]; inv = pow(M[rk][c], -1, p); M[rk] = [(x * inv) % p for x in M[rk]]
        for i in range(len(M)):
            if i != rk and M[i][c]:
                f = M[i][c]; M[i] = [(a - f * b) % p for a, b in zip(M[i], M[rk])]
        rk += 1
    return rk
def matchings(items):
    if not items: yield []; return
    a = items[0]
    for k in range(1, len(items)):
        b = items[k]; rest = items[1:k] + items[k + 1:]
        for m in matchings(rest): yield [(a, b)] + m
ranks = Counter(); best = None
for mt in matchings(Xu):
    r = rank_mod(gram(mt).tolist()); ranks[r] += 1
    if best is None or r < best[0]: best = (r, mt)
print('Gram rank of N[v] u N[u] over all', sum(ranks.values()), 'matchings:', dict(sorted(ranks.items())))
print('minimum attained e.g. by', [(a[1], b[1]) for a, b in best[1]])
