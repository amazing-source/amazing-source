"""Audit of the 'constant block not PSD' alarm seen once during the order-8 SDP run (TWIST99.md §3).

The alarm came from a version of the block builder that read igraph's isomorphism maps in the wrong
direction (igraph returns maps from the second graph to the first), so some embeddings did not induce the
root graph.  This script shows:
  1. the buggy builder raises the same two alarms for the 9- and 243-vertex graphs, which exist;
  2. the fixed builder raises none, for N = 2, 7, 11;
  3. on the real Berlekamp-van Lint-Seidel graph srg(243,22,1,2), brute-force moment matrices of the two
     alarmed roots are PSD and equal the fixed formula entry by entry; the buggy formula is off by ~1e8.
Usage: python3 check_block_alarm.py
"""
import itertools
from math import comb
from collections import defaultdict
import numpy as np
import igraph as ig
import local_counting as lc
import flag_sdp as fs


def blocks_buggy(types, M, idx, const, n):
    out = {}; flags = {}
    for t, s in [(t, s) for t in range(1, M) for s in range(1, M) if t + 2 * s <= M]:
        fam = {}
        for w in range(0, s + 1):
            m = t + 2 * s - w
            if m > M or m < t + s:
                continue
            for keyT, (adj, _) in types[m].items():
                zf = comb(n, m) / comb(n, t + 2 * s) * const[idx[keyT]]
                local = defaultdict(int)
                for S in itertools.combinations(range(m), t):
                    sub = [sum(1 << b for b, x in enumerate(S) if (adj[u] >> x) & 1) for u in S]
                    skey, g = lc.canon(sub, t)
                    radj = types[t][skey][0]
                    rg = ig.Graph(n=t, edges=[(a, b) for a in range(t) for b in range(a + 1, t) if (radj[a] >> b) & 1])
                    for iso in rg.get_isomorphisms_vf2(g):
                        theta = tuple(S[iso[i]] for i in range(t))          # the bug: wrong direction
                        rest = [x for x in range(m) if x not in theta]
                        for U in itertools.combinations(rest, s):
                            others = [x for x in rest if x not in U]
                            for W in itertools.combinations(U, w):
                                Up = tuple(sorted(others + list(W)))
                                local[(skey, fs.flag_key(adj, theta, U), fs.flag_key(adj, theta, Up))] += 1
                for (skey, fa, fb), c in local.items():
                    fl, coef = fam.setdefault(skey, ({}, defaultdict(float)))
                    a = fl.setdefault(fa, len(fl)); b = fl.setdefault(fb, len(fl))
                    coef[(a, b)] += c * zf
        for skey, (fl, coef) in fam.items():
            C = np.zeros((len(fl), len(fl)))
            for (a, b), v in coef.items():
                C[a, b] += v
            out[(skey, s)] = C; flags[(skey, s)] = sorted(fl, key=fl.get)
    return out, flags


def rel_min_eig(C):
    C = (C + C.T) / 2
    return np.linalg.eigvalsh(C).min() / max(np.abs(C).max(), 1e-300)


def bvls():
    g = [2, 0, 1, 2, 1, 1]                        # x^5 + x^4 - x^3 + x^2 - 1 over F_3, low degree first
    G = np.zeros((6, 11), dtype=int)
    for r in range(6):
        G[r, r:r + 6] = g
    A = G.copy() % 3; piv = []; r = 0
    for c in range(11):
        p = next((i for i in range(r, 6) if A[i, c] % 3), None)
        if p is None:
            continue
        A[[r, p]] = A[[p, r]]; A[r] = (A[r] * pow(int(A[r, c]), -1, 3)) % 3
        for i in range(6):
            if i != r and A[i, c]:
                A[i] = (A[i] - A[i, c] * A[r]) % 3
        piv.append(c); r += 1
    H = []
    for f in [c for c in range(11) if c not in piv]:
        v = np.zeros(11, dtype=int); v[f] = 1
        for i, c in enumerate(piv):
            v[c] = (-A[i, f]) % 3
        H.append(v)
    H = np.array(H)
    K = [tuple(H[:, i] % 3) for i in range(11)] + [tuple((-H[:, i]) % 3) for i in range(11)]
    V = list(itertools.product(range(3), repeat=5)); ix = {v: i for i, v in enumerate(V)}
    Adj = np.zeros((243, 243), dtype=bool)
    for v in V:
        for kv in K:
            Adj[ix[v], ix[tuple((a + b) % 3 for a, b in zip(v, kv))]] = True
    return Adj


if __name__ == '__main__':
    M = 5
    for N in (2, 7, 11):
        types, allkeys, idx, const, lin, q6, pr, n, k = fs.affine_maps(N, M)
        fixed = fs.blocks_affine(types, M, idx, const, lin, n)
        buggy, _ = blocks_buggy(types, M, idx, const, n)
        fneg = [key for key, (C0, CL) in fixed.items() if rel_min_eig(C0) < -1e-9]
        bneg = [(key, round(rel_min_eig(C), 4)) for key, C in buggy.items() if rel_min_eig(C) < -1e-9]
        print(f'N = {N} (n = {n}): fixed builder non-PSD blocks {len(fneg)}; buggy builder alarms {bneg}', flush=True)
    Adj = bvls()
    AA = Adj.astype(int) @ Adj.astype(int)
    print('BvLS: degrees', set(Adj.sum(1).tolist()), 'lambda', {int(AA[i, j]) for i in range(243) for j in range(243) if Adj[i, j]},
          'mu', {int(AA[i, j]) for i in range(243) for j in range(243) if i != j and not Adj[i, j]})
    types, allkeys, idx, const, lin, q6, pr, n, k = fs.affine_maps(11, M)
    fixed = fs.blocks_affine(types, M, idx, const, lin, n)
    buggy, bflags = blocks_buggy(types, M, idx, const, n)
    for skey in [(3, ((1, 2),)), (3, ((0, 2), (1, 2)))]:
        radj = types[3][skey][0]
        pat = [(i, j, (radj[i] >> j) & 1) for i in range(3) for j in range(i + 1, 3)]
        truth = defaultdict(int)
        for b in range(1, 243):                   # Cayley graph: fix theta_0 = 0, multiply by 243
            for c in range(1, 243):
                if b == c:
                    continue
                th = (0, b, c)
                if any(bool(Adj[th[i], th[j]]) != bool(e) for i, j, e in pat):
                    continue
                mask = Adj[0].astype(int) + 2 * Adj[b].astype(int) + 4 * Adj[c].astype(int)
                mask[[0, b, c]] = -1
                X = np.bincount(mask[mask >= 0], minlength=8)
                for a1 in range(8):
                    for a2 in range(8):
                        truth[(a1, a2)] += 243 * int(X[a1]) * int(X[a2])
        T = np.zeros((8, 8))
        for (a1, a2), v in truth.items():
            T[a1, a2] = v
        line = f'root {skey}: brute force on BvLS rel. min eigenvalue {rel_min_eig(T):.1e};'
        for name, C, fl in (('fixed', fixed[(skey, 1)][0], fs.FLAGS[(skey, 1)]), ('buggy', buggy[(skey, 1)], bflags[(skey, 1)])):
            Cf = C * comb(n, 5)
            diff = max(abs(Cf[a, b] - truth.get((fa[0][0], fb[0][0]), 0)) for a, fa in enumerate(fl) for b, fb in enumerate(fl))
            line += f' {name} formula max entry difference {diff:.3g} (rel. min eigenvalue {rel_min_eig(C):.4f});'
        print(line + f' entries up to {int(T.max())}', flush=True)
