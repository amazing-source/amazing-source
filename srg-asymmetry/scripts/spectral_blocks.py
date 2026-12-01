"""Spectral flag blocks for srg(2N^2+1, 2N, 1, 2).

Let phi: V -> R^m be the Euclidean representation of an eigenvalue theta (rows of the minimal idempotent E), so
<phi(u), phi(w)> is proportional to 1, u1 = theta/k, u2 = (-1-theta)/(n-k-1) for u = w, u ~ w, u !~ w.
For a labelled root theta-embedding and a flag F with s extension vertices put
    Phi_theta(F) = sum over s-sets U of type F of  sum_{u in U} phi(u).
Then  B_sigma = sum_theta Gram(Phi_theta(F))_{F,G}  is PSD, and
    B_sigma[F, G] = sum over (theta, U, W) of  (#{u = w} + u1 #{u ~ w} + u2 #{u !~ w, u != w}),  u in U, w in W,
a linear combination of induced counts of order t + 2s - |U n W|.  The ordinary block is the kernel J
(all weights 1); E_r and E_s give new constraints that carry the eigenvalues.
The counts (c_eq, c_adj, c_non) are stored N-independently.
"""
import sys, os, time, pickle, itertools
from math import comb
from collections import defaultdict
import numpy as np
import igraph as ig
import local_counting as lc
from order9_sdp import canon_flag_raw


def build_spectral(M=9, plan=None, verbose=True, types=None):
    if types is None:
        types, ext = lc.build_types(M)
    allkeys = [key for m in range(1, M + 1) for key in types[m]]
    idx = {key: i for i, key in enumerate(allkeys)}
    if plan is None:
        plan = [(t, s) for t in range(0, M) for s in range(1, M) if t + 2 * s <= M]
    blocks = {}
    for t, s in plan:
        t0 = time.time()
        memo_sub, memo_flag = {}, {}
        fam = defaultdict(lambda: ({}, [], [], [], [], [], []))
        for w in range(0, s + 1):
            m = t + 2 * s - w
            if m > M or m < max(t + s, 1):
                continue
            for keyT, (adj, _) in types[m].items():
                jT = idx[keyT]
                V = range(m)
                local = defaultdict(lambda: np.zeros(3, np.int64))
                for S in itertools.combinations(V, t):
                    sub = tuple(sum(1 << b for b, x in enumerate(S) if (adj[u] >> x) & 1) for u in S)
                    ent = memo_sub.get(sub)
                    if ent is None:
                        if t == 0:
                            ent = ('root0', [()])
                        else:
                            skey, g = lc.canon(list(sub), t)
                            radj = types[t][skey][0]
                            rg = ig.Graph(n=t, edges=[(a, b) for a in range(t) for b in range(a + 1, t)
                                                      if (radj[a] >> b) & 1])
                            perms = []
                            for iso in rg.get_isomorphisms_vf2(g):
                                inv = [0] * t
                                for x in range(t):
                                    inv[iso[x]] = x
                                perms.append(tuple(inv))
                            ent = (skey, perms)
                        memo_sub[sub] = ent
                    skey, perms = ent
                    rest = [x for x in V if x not in S]
                    for inv in perms:
                        theta = tuple(S[inv[i]] for i in range(t))
                        mask = {u: sum(1 << i for i, x in enumerate(theta) if (adj[u] >> x) & 1) for u in rest}

                        def fk(U):
                            raw = (tuple(mask[u] for u in U),
                                   tuple((adj[U[a]] >> U[b]) & 1 for a in range(s) for b in range(a + 1, s)))
                            r = memo_flag.get(raw)
                            if r is None:
                                r = canon_flag_raw(raw[0], raw[1], s); memo_flag[raw] = r
                            return r
                        for U in itertools.combinations(rest, s):
                            others = [x for x in rest if x not in U]
                            fa = fk(U)
                            for W in itertools.combinations(U, w):
                                Up = tuple(sorted(others + list(W)))
                                ce = ca = cn = 0
                                for u in U:
                                    for x in Up:
                                        if u == x:
                                            ce += 1
                                        elif (adj[u] >> x) & 1:
                                            ca += 1
                                        else:
                                            cn += 1
                                local[(skey, fa, fk(Up))] += (ce, ca, cn)
                for (skey, fa, fb), c in local.items():
                    fl, la, lb, lT, le, lad, lno = fam[skey]
                    a = fl.setdefault(fa, len(fl)); b = fl.setdefault(fb, len(fl))
                    la.append(a); lb.append(b); lT.append(jT); le.append(c[0]); lad.append(c[1]); lno.append(c[2])
        for skey, (fl, la, lb, lT, le, lad, lno) in fam.items():
            blocks[(t, s, skey)] = (sorted(fl, key=fl.get), np.array(la, np.int32), np.array(lb, np.int32),
                                    np.array(lT, np.int32), np.array(le, np.int64), np.array(lad, np.int64),
                                    np.array(lno, np.int64))
        if verbose:
            print(f'  spectral blocks t={t}, s={s}: {len(fam)} roots ({time.time() - t0:.0f}s)', flush=True)
    return types, allkeys, blocks


def cos_pair(N, which):
    n, k = 2 * N * N + 1, 2 * N
    rt = int(round((8 * N - 7) ** 0.5)); assert rt * rt == 8 * N - 7
    th = (-1 + rt) // 2 if which == 'r' else (-1 - rt) // 2
    return th / k, (-1 - th) / (n - k - 1)
