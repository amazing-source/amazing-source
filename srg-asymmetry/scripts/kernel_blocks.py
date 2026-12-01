"""Tensor-kernel spectral flag blocks for srg(2N^2+1, 2N, 1, 2).

phi_r, phi_s: Euclidean representations of the eigenvalues r, s (rows of the minimal idempotents, scaled so that
<phi(u), phi(w)> = 1, u1, u2 for u = w, u ~ w, u !~ w).  For a set U put psi(U) = sum_{u in U} phi(u).  For
a = <psi_r(U), psi_r(W)> and b = <psi_s(U), psi_s(W)> every product a^i b^j is a PSD kernel on sets (Schur
product theorem: it is the Gram kernel of psi_r^{(x)i} (x) psi_s^{(x)j}).  For a root theta and flags F (types of
s-sets relative to theta),  B_sigma[F, G] = sum_theta sum_{U in F, W in G} a^i b^j  is PSD; its entries are linear
in induced counts.  (i, j) = (0, 0) is the ordinary flag block; (1,0), (0,1) the linear spectral blocks; higher
products extend Delsarte's inequalities (sum over lines of psi^(x)3 for (0,3)) to rooted configurations.
"""
import itertools, time
from collections import defaultdict
import numpy as np
import igraph as ig
import local_counting as lc
from order9_sdp import canon_flag_raw
from spectral_blocks import cos_pair

KERNELS = [(1, 0), (0, 1), (2, 0), (1, 1), (0, 2), (3, 0), (2, 1), (1, 2), (0, 3)]


def build_kernel_blocks(N, M=8, plan=None, verbose=True, types=None, kernels=KERNELS, smin=2, ext=False, counts=False):
    if types is None:
        types, ext = lc.build_types(M)
    allkeys = [key for m in range(1, M + 1) for key in types[m]]
    idx = {key: i for i, key in enumerate(allkeys)}
    r1, r2 = cos_pair(N, 'r'); s1, s2 = cos_pair(N, 's')
    if plan is None:
        plan = [(t, s) for t in range(0, M) for s in range(smin, M) if t + 2 * s <= M]
    nk = len(kernels)
    blocks = {}
    for t, s in plan:
        t0 = time.time()
        memo_sub, memo_flag = {}, {}
        fam = defaultdict(lambda: ({}, [], [], [], []))
        for w in range(0, s + 1):
            m = t + 2 * s - w
            if m > M or m < max(t + s, 1):
                continue
            for keyT, (adj, _) in types[m].items():
                jT = idx[keyT]
                V = range(m)
                local = defaultdict(lambda: np.zeros(3 if counts else nk, np.int64 if counts else float))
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
                                a = ce + r1 * ca + r2 * cn
                                b = ce + s1 * ca + s2 * cn
                                if counts:
                                    local[(skey, fa, fk(Up))] += np.array([ce, ca, cn])
                                else:
                                    local[(skey, fa, fk(Up))] += np.array([a ** i * b ** j for i, j in kernels])
                                if ext and w == s and t > 0:
                                    for ri in range(t):
                                        na = sum((adj[u] >> theta[ri]) & 1 for u in U)
                                        a = r1 * na + r2 * (s - na); b = s1 * na + s2 * (s - na)
                                        v = (np.array([0, na, s - na]) if counts
                                             else np.array([a ** i * b ** j for i, j in kernels]))
                                        local[(skey, ('root', ri), fa)] += v
                                        local[(skey, fa, ('root', ri))] += v
                for (skey, fa, fb), c in local.items():
                    fl, la, lb, lT, lv = fam[skey]
                    ia = fl.setdefault(fa, len(fl)); ib = fl.setdefault(fb, len(fl))
                    la.append(ia); lb.append(ib); lT.append(jT); lv.append(c)
        if ext and t > 0:
            for keyT, (adj, _) in types[t].items():
                jT = idx[keyT]
                S = tuple(range(t))
                sub = tuple(adj[u] & ((1 << t) - 1) for u in S)
                skey, g = lc.canon(list(sub), t)
                radj = types[t][skey][0]
                rg = ig.Graph(n=t, edges=[(a, b) for a in range(t) for b in range(a + 1, t) if (radj[a] >> b) & 1])
                fl, la, lb, lT, lv = fam[skey]
                for iso in rg.get_isomorphisms_vf2(g):
                    inv = [0] * t
                    for x in range(t):
                        inv[iso[x]] = x
                    theta = tuple(S[inv[i]] for i in range(t))
                    for ri in range(t):
                        for rj in range(t):
                            if ri == rj:
                                a = b = 1.0; cv = [1, 0, 0]
                            elif (adj[theta[ri]] >> theta[rj]) & 1:
                                a, b = r1, s1; cv = [0, 1, 0]
                            else:
                                a, b = r2, s2; cv = [0, 0, 1]
                            ia = fl.setdefault(('root', ri), len(fl)); ib = fl.setdefault(('root', rj), len(fl))
                            la.append(ia); lb.append(ib); lT.append(jT)
                            lv.append(np.array(cv, np.int64) if counts else np.array([a ** i * b ** j for i, j in kernels]))
        for skey, (fl, la, lb, lT, lv) in fam.items():
            blocks[(t, s, skey)] = (sorted(fl, key=fl.get), np.array(la, np.int32), np.array(lb, np.int32),
                                    np.array(lT, np.int32), np.array(lv))
        if verbose:
            print(f'  kernel blocks t={t}, s={s}: {len(fam)} roots ({time.time() - t0:.0f}s)', flush=True)
    return types, allkeys, blocks


def kernel_ops(blocks, n, order, nT, kernels=KERNELS, which=None):
    """One operator per (block, kernel)."""
    import scipy.sparse as sp
    from math import comb
    ops = []
    for (t, s, skey), (flags, a, b, T, V) in blocks.items():
        d = len(flags)
        zf = np.array([comb(n, int(order[j])) / comb(n, t + 2 * s) for j in T]) if len(T) else np.zeros(0)
        for q, kij in enumerate(kernels):
            if which is not None and kij not in which:
                continue
            vals = V[:, q] * zf
            S = sp.csr_matrix((vals, (a.astype(np.int64) * d + b, T)), shape=(d * d, nT))
            S = (S + sp.csr_matrix((vals, (b.astype(np.int64) * d + a, T)), shape=(d * d, nT))) * 0.5
            S.eliminate_zeros()
            if S.nnz:
                ops.append((('ker%d%d' % kij, t, s, skey), d, S))
    return ops
