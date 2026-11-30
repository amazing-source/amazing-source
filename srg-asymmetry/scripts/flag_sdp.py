"""Finite-n flag-algebra SDP for srg(2N^2+1, 2N, 1, 2), on top of local_counting.py.

For a labelled root graph sigma (t vertices) and s >= 1, let X_F(theta) be the number of s-sets U outside an
embedding theta of sigma such that theta + U induces the flag F.  For every theta the vector (X_F(theta))_F is
real, so  M_sigma = sum_theta X X^T  is positive semidefinite.  Each entry of M_sigma counts triples
(theta, U, U'), hence is a fixed linear combination of induced counts z_T with |T| = t + 2s - |U n U'|.
With t + 2s <= M every entry is affine in the free parameters of the order-M local-counting solution.

We maximise and minimise n3 (twisted quadrilaterals = total transport twist) subject to
    z_T >= 0 (all types up to order M)   and   M_sigma >= 0 (all sigma, all admissible s).
Usage: python3 flag_sdp.py N M
"""
import sys, itertools, time
from math import comb
from fractions import Fraction
from collections import defaultdict
import numpy as np
import igraph as ig
import local_counting as lc


def affine_maps(N, M):
    types, allkeys, idx, R, rank, pivots, free, consistent, q6, pr, n, k = lc.solve(N, M)
    assert consistent
    nv = len(allkeys); F = len(free)
    fpos = {j: t for t, j in enumerate(free)}
    const = np.zeros(nv); lin = np.zeros((nv, F))
    for r, p in enumerate(pivots):
        if p == nv:
            continue
        for j in free:
            v = R[r, j]
            if v != 0:
                lin[p, fpos[j]] = -float(int(v.p)) / float(int(v.q))
        v = R[r, nv]
        const[p] = float(int(v.p)) / float(int(v.q))
    for j in free:
        lin[j, fpos[j]] = 1.0
    return types, allkeys, idx, const, lin, q6, pr, n, k


def flag_key(adj, theta, U):
    """Canonical key of the flag (theta labelled in order, U unlabelled)."""
    best = None
    for perm in itertools.permutations(U):
        masks = tuple(sum(1 << i for i, x in enumerate(theta) if (adj[u] >> x) & 1) for u in perm)
        inner = tuple((adj[perm[a]] >> perm[b]) & 1 for a in range(len(perm)) for b in range(a + 1, len(perm)))
        key = (masks, inner)
        if best is None or key < best:
            best = key
    return best


FLAGS = {}


def blocks_affine(types, M, idx, const, lin, n):
    """For every block (sigma, s) return (C0, CL): M_sigma = C0 + sum_i p_i CL[i], scaled by 1/C(n, t+2s).
    Coefficients are accumulated directly, so memory stays small."""
    F = lin.shape[1]
    blocks = {}
    plan = [(t, s) for t in range(1, M) for s in range(1, M) if t + 2 * s <= M]
    for t, s in plan:
        t0 = time.time()
        fam = {}                                   # sigma key -> (flag index dict, coefficient dict)
        for w in range(0, s + 1):
            m = t + 2 * s - w
            if m > M or m < t + s:
                continue
            for keyT, (adj, _) in types[m].items():
                j = idx[keyT]
                zfac = comb(n, m) / comb(n, t + 2 * s)
                vec = np.concatenate(([const[j]], lin[j])) * zfac
                V = range(m)
                local = defaultdict(int)
                for S in itertools.combinations(V, t):
                    sub = [sum(1 << b for b, x in enumerate(S) if (adj[u] >> x) & 1) for u in S]
                    skey, g = lc.canon(sub, t)
                    radj = types[t][skey][0]
                    rg = ig.Graph(n=t, edges=[(a, b) for a in range(t) for b in range(a + 1, t) if (radj[a] >> b) & 1])
                    for iso in rg.get_isomorphisms_vf2(g):  # igraph: iso[x] = rep vertex for vertex x of g
                        inv = [0] * t
                        for x in range(t):
                            inv[iso[x]] = x
                        theta = tuple(S[inv[i]] for i in range(t))
                        rest = [x for x in V if x not in theta]
                        for U in itertools.combinations(rest, s):
                            others = [x for x in rest if x not in U]
                            for W in itertools.combinations(U, w):
                                Up = tuple(sorted(others + list(W)))
                                local[(skey, flag_key(adj, theta, U), flag_key(adj, theta, Up))] += 1
                for (skey, fa, fb), c in local.items():
                    fl, coef = fam.setdefault(skey, ({}, defaultdict(lambda: np.zeros(F + 1))))
                    a = fl.setdefault(fa, len(fl)); b = fl.setdefault(fb, len(fl))
                    coef[(a, b)] += c * vec
        for skey, (fl, coef) in fam.items():
            d = len(fl)
            C0 = np.zeros((d, d)); CL = np.zeros((F, d, d))
            for (a, b), v in coef.items():
                C0[a, b] += v[0]; CL[:, a, b] += v[1:]
            blocks[(skey, s)] = (C0, CL)
            FLAGS[(skey, s)] = sorted(fl, key=fl.get)
        print(f'  block family t={t}, s={s} done ({time.time() - t0:.0f}s)', flush=True)
    return blocks


def run(N, M, solver='CLARABEL', cache=None):
    """Optimise n3 over {y >= 0, all PSD blocks}.  The free parameters are rescaled to the LP bounding box."""
    import cvxpy as cp, pickle, os
    from scipy.optimize import linprog
    types, allkeys, idx, const, lin, q6, pr, n, k = affine_maps(N, M)
    F = lin.shape[1]
    if cache and os.path.exists(cache):
        blocks = pickle.load(open(cache, 'rb'))
    else:
        blocks = blocks_affine(types, M, idx, const, lin, n)
        if cache:
            pickle.dump(blocks, open(cache, 'wb'))
    # LP bounding box of the free parameters
    lo = np.zeros(F); hi = np.zeros(F)
    for i in range(F):
        c = np.zeros(F); c[i] = 1
        r1 = linprog(c, A_ub=-lin, b_ub=const, bounds=[(None, None)] * F, method='highs')
        r2 = linprog(-c, A_ub=-lin, b_ub=const, bounds=[(None, None)] * F, method='highs')
        lo[i], hi[i] = r1.fun, -r2.fun
    span = np.where(hi - lo > 0, hi - lo, 1.0)
    # p = lo + span * u
    u = cp.Variable(F)
    linu = lin * span; constu = const + lin @ lo
    rows = np.abs(linu).max(1) + np.abs(constu)
    rows[rows == 0] = 1
    cons = [(linu / rows[:, None]) @ u + constu / rows >= 0]
    sizes = []; bad_const = []
    for (sk, s), (C0, CL) in blocks.items():
        C0u = C0 + np.tensordot(lo, CL, axes=1)
        CLu = CL * span[:, None, None]
        active = [i for i in range(F) if np.abs(CLu[i]).max() > 0]
        sc = max(np.abs(C0u).max(), max((np.abs(CLu[i]).max() for i in active), default=0), 1e-300)
        if not active:
            ev = np.linalg.eigvalsh((C0u + C0u.T) / 2).min() / sc
            if ev < -1e-9:
                bad_const.append((sk, s, ev))
            continue
        Mexpr = cp.Constant(C0u / sc) + sum(cp.Constant(CLu[i] / sc) * u[i] for i in active)
        cons.append((Mexpr + Mexpr.T) / 2 >> 0)
        sizes.append(C0.shape[0])
    print(f'  {len(sizes)} PSD blocks with free parameters, sizes {sorted(sizes)}; constant blocks not PSD: {bad_const}',
          flush=True)
    jq = idx[q6]
    n3u = (linu[jq] @ u + constu[jq]) * comb(n, 6)
    out = {}
    for sense in ('min', 'max'):
        prob = cp.Problem(cp.Minimize(n3u) if sense == 'min' else cp.Maximize(n3u), cons)
        try:
            prob.solve(solver=solver)
        except Exception as e:
            print('  ', solver, 'failed:', e, '-> SCS', flush=True)
            prob.solve(solver='SCS', max_iters=500000, eps=1e-9)
        out[sense] = (prob.status, prob.value)
        print(f'  {sense} n3 = {prob.value} ({prob.status})', flush=True)
    return out


if __name__ == '__main__':
    run(int(sys.argv[1]), int(sys.argv[2]), cache=sys.argv[3] if len(sys.argv) > 3 else None)
