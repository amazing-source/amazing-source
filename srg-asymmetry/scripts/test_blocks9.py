"""Brute-force check of order9_sdp.build_blocks: on random graphs with lambda <= 1, mu <= 2 (so every induced
subgraph is a configuration type), compare  sum_theta X X^T  computed directly with  sum_T c(F1, F2; T) z_T,
where z_T are the induced counts of the test graph.
Usage: python3 test_blocks9.py M nvert seed
"""
import sys, itertools, random
from collections import defaultdict
import numpy as np
import igraph as ig
import local_counting as lc
import order9_sdp as o


def random_local_graph(nv, seed):
    rnd = random.Random(seed)
    adj = [0] * nv
    pairs = [(i, j) for i in range(nv) for j in range(i + 1, nv)]
    rnd.shuffle(pairs)

    def ok(adj):
        for i in range(nv):
            for j in range(i + 1, nv):
                cn = bin(adj[i] & adj[j]).count('1')
                if (adj[i] >> j) & 1:
                    if cn > 1:
                        return False
                elif cn > 2:
                    return False
        return True
    for i, j in pairs:
        adj[i] |= 1 << j; adj[j] |= 1 << i
        if not ok(adj):
            adj[i] &= ~(1 << j); adj[j] &= ~(1 << i)
    return adj


def main(M, nv, seed):
    types, allkeys, blocks = o.build_blocks(M, verbose=False)
    idx = {key: i for i, key in enumerate(allkeys)}
    G = random_local_graph(nv, seed)
    print(f'test graph: {nv} vertices, {sum(bin(a).count("1") for a in G) // 2} edges', flush=True)
    # induced counts z_T
    z = np.zeros(len(allkeys))
    for m in range(1, M + 1):
        for S in itertools.combinations(range(nv), m):
            sub = [sum(1 << b for b, x in enumerate(S) if (G[u] >> x) & 1) for u in S]
            z[idx[lc.canon(sub, m)[0]]] += 1
    worst = 0.0; nchk = 0
    for (t, s, skey), (flags, a, b, T, c) in blocks.items():
        d = len(flags); fpos = {f: i for i, f in enumerate(flags)}
        Mf = np.zeros((d, d))
        np.add.at(Mf, (a, b), c * z[T])
        Md = np.zeros((d, d))
        radj = None if t == 0 else types[t][skey][0]
        for theta in itertools.permutations(range(nv), t):
            if t and any(((G[theta[i]] >> theta[j]) & 1) != ((radj[i] >> j) & 1)
                         for i in range(t) for j in range(i + 1, t)):
                continue
            X = np.zeros(d)
            rest = [x for x in range(nv) if x not in theta]
            for U in itertools.combinations(rest, s):
                masks = tuple(sum(1 << i for i, x in enumerate(theta) if (G[u] >> x) & 1) for u in U)
                inner = tuple((G[U[p]] >> U[q]) & 1 for p in range(s) for q in range(p + 1, s))
                X[fpos[o.canon_flag_raw(masks, inner, s)]] += 1
            Md += np.outer(X, X)
        err = np.abs(Mf - Md).max()
        worst = max(worst, err); nchk += 1
        if err > 1e-9:
            print(f'  MISMATCH block t={t} s={s} root {skey}: max diff {err}', flush=True)
    print(f'checked {nchk} blocks (orders <= {M}); max |formula - direct| = {worst}', flush=True)


if __name__ == '__main__':
    main(int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]))
