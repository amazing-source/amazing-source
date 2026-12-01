"""Order-9 flag SDP for srg(2N^2+1, 2N, 1, 2).

Densities y_T of all 6534 configuration types on <= 9 vertices are affine in 57 parameters: the 9 free parameters
of the exact order-8 local-counting solution (local_counting.py) and the 48 new ones of order 9 (order9.py, QR).
Constraints: y_T >= 0 for all T, and M_sigma >= 0 for every block (sigma on t vertices, s extra vertices,
t + 2s <= 9, including the root-free blocks t = 0).  Blocks are stored as sparse integer counts
c(sigma; F1, F2; T) (N-independent): M_sigma[F1, F2] = sum_T c * C(n, |T|) / C(n, t + 2s) * y_T.
Cutting planes (Kelley) in the LP-box-rescaled parameters.
Usage: python3 order9_sdp.py N [rounds]
"""
import sys, os, time, pickle, itertools
from math import comb
from collections import defaultdict
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog
import igraph as ig
import local_counting as lc

CACHE = os.environ.get('ORDER9_CACHE', '/tmp/order9_cache')


def canon_flag_raw(masks, inner, s):
    pos = {}
    q = 0
    for a in range(s):
        for b in range(a + 1, s):
            pos[(a, b)] = q; q += 1
    best = None
    for perm in itertools.permutations(range(s)):
        mk = tuple(masks[perm[a]] for a in range(s))
        inn = tuple(inner[pos[(min(perm[a], perm[b]), max(perm[a], perm[b]))]]
                    for a in range(s) for b in range(a + 1, s))
        key = (mk, inn)
        if best is None or key < best:
            best = key
    return best


def build_blocks(M=9, verbose=True):
    """Return (types, allkeys, blocks) with blocks[(t, s, skey)] = (flags, a, b, T, c) as numpy arrays."""
    types, ext = lc.build_types(M)
    allkeys = [key for m in range(1, M + 1) for key in types[m]]
    idx = {key: i for i, key in enumerate(allkeys)}
    plan = [(t, s) for t in range(0, M) for s in range(1, M) if t + 2 * s <= M]
    blocks = {}
    for t, s in plan:
        t0 = time.time()
        memo_sub = {}
        memo_flag = {}
        fam = defaultdict(lambda: ({}, [], [], [], []))   # skey -> (flag index, a, b, T, c)
        for w in range(0, s + 1):
            m = t + 2 * s - w
            if m > M or m < max(t + s, 1):
                continue
            for keyT, (adj, _) in types[m].items():
                jT = idx[keyT]
                V = range(m)
                local = defaultdict(int)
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
                            for iso in rg.get_isomorphisms_vf2(g):   # iso[x] = rep vertex of vertex x of g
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
                                local[(skey, fa, fk(Up))] += 1
                for (skey, fa, fb), c in local.items():
                    fl, la, lb, lT, lc_ = fam[skey]
                    a = fl.setdefault(fa, len(fl)); b = fl.setdefault(fb, len(fl))
                    la.append(a); lb.append(b); lT.append(jT); lc_.append(c)
        for skey, (fl, la, lb, lT, lc_) in fam.items():
            flags = sorted(fl, key=fl.get)
            blocks[(t, s, skey)] = (flags, np.array(la, np.int32), np.array(lb, np.int32),
                                    np.array(lT, np.int32), np.array(lc_, np.int64))
        if verbose:
            sizes = sorted(len(blocks[(t, s, k)][0]) for k in fam)
            print(f'  blocks t={t}, s={s}: {len(fam)} roots, sizes {sizes[:3]}..{sizes[-3:]} '
                  f'({time.time() - t0:.0f}s)', flush=True)
    return types, allkeys, blocks


def parametrisation(N, allkeys):
    """y = Y @ (1, params) for all types of order <= 9 (params: 9 order-8 + order-9 free)."""
    import order9
    d = order9.main(N)
    import flag_sdp as fs
    types8, allkeys8, idx8, const8, lin8, q6, pr, n, k = fs.affine_maps(N, 8)
    F = lin8.shape[1]
    keys9 = d['keys9']; piv = d['piv']; r = d['r']; Y0 = d['Y0']; K = d['K']
    nq = len(keys9) - r
    P = F + nq
    Y = np.zeros((len(allkeys), 1 + P))
    pos = {key: i for i, key in enumerate(allkeys)}
    for j, key in enumerate(allkeys8):
        Y[pos[key], 0] = const8[j]; Y[pos[key], 1:1 + F] = lin8[j]
    rows9 = np.array([pos[keys9[i]] for i in range(len(keys9))])
    Y[rows9[piv[:r]], :1 + F] = Y0
    Y[rows9[piv[:r]], 1 + F:] = K
    for i in range(nq):
        Y[rows9[piv[r + i]], 1 + F + i] = 1.0
    return Y, pos[q6], n


def main(N, rounds=200):
    os.makedirs(CACHE, exist_ok=True)
    bc = os.path.join(CACHE, 'blocks9.pkl')
    if os.path.exists(bc):
        types, allkeys, blocks = pickle.load(open(bc, 'rb'))
    else:
        types, allkeys, blocks = build_blocks(9)
        pickle.dump((types, allkeys, blocks), open(bc, 'wb'))
    Y, jq, n = parametrisation(N, allkeys)
    nT, P1 = Y.shape; P = P1 - 1
    order = np.array([key[0] for key in allkeys])
    # LP box of the parameters
    A_ub = -Y[:, 1:]; b_ub = Y[:, 0]
    rs = np.abs(A_ub).max(1) + np.abs(b_ub); rs[rs == 0] = 1
    A_ub = A_ub / rs[:, None]; b_ub = b_ub / rs
    lo = np.zeros(P); hi = np.zeros(P)
    for i in range(P):
        c = np.zeros(P); c[i] = 1
        r1 = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)] * P, method='highs')
        r2 = linprog(-c, A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)] * P, method='highs')
        assert r1.status == 0 and r2.status == 0, (i, r1.message, r2.message)
        lo[i], hi[i] = r1.fun, -r2.fun
    span = np.where(hi - lo > 1e-12, hi - lo, 1.0)
    # params = lo + span * u ; y = Yu @ (1, u)
    Yu = np.zeros_like(Y)
    Yu[:, 0] = Y[:, 0] + Y[:, 1:] @ lo
    Yu[:, 1:] = Y[:, 1:] * span
    A0 = -Yu[:, 1:]; b0 = Yu[:, 0]
    rs = np.abs(A0).max(1) + np.abs(b0); rs[rs == 0] = 1
    A0 = A0 / rs[:, None]; b0 = b0 / rs
    cq = Yu[jq, 1:] * comb(n, 6); dq = Yu[jq, 0] * comb(n, 6)
    lp = {}
    for sense in ('min', 'max'):
        r = linprog(cq if sense == 'min' else -cq, A_ub=A0, b_ub=b0, bounds=[(0, 1)] * P, method='highs')
        lp[sense] = dq + cq @ r.x
    print(f'N = {N}: {nT} densities, {P} parameters; LP (y >= 0 through order 9): n3 in [{lp["min"]:.3f}, {lp["max"]:.3f}]',
          flush=True)
    # sparse block operators: vec(M) = S @ y
    ops = []
    for (t, s, skey), (flags, a, b, T, c) in blocks.items():
        d = len(flags)
        zf = np.array([comb(n, int(order[j])) / comb(n, t + 2 * s) for j in T])
        S = sp.csr_matrix((c * zf, (a.astype(np.int64) * d + b, T)), shape=(d * d, nT))
        S = (S + sp.csr_matrix((c * zf, (b.astype(np.int64) * d + a, T)), shape=(d * d, nT))) * 0.5
        SY = (S @ Yu)                                   # d*d x (1+P), dense-able per block
        sc = max(np.abs(SY).max(), 1e-300)
        ops.append(((t, s, skey), d, S, sc))
    print(f'  {len(ops)} PSD blocks, sizes up to {max(o[1] for o in ops)}', flush=True)
    res = {}
    for sense in ('min', 'max'):
        cuts_A, cuts_b = [], []
        t0 = time.time()
        for rnd in range(rounds):
            A = np.vstack([A0] + cuts_A) if cuts_A else A0
            b = np.concatenate([b0, np.array(cuts_b)]) if cuts_b else b0
            r = linprog(cq if sense == 'min' else -cq, A_ub=A, b_ub=b, bounds=[(0, 1)] * P, method='highs')
            if r.status != 0:
                print(f'  {sense}: LP status {r.status}: {r.message}', flush=True)
                res[sense] = ('status %d' % r.status, None); break
            u = r.x; val = dq + cq @ u
            y = Yu @ np.concatenate(([1.0], u))
            added = 0; worst = 0.0
            for key, d, S, sc in ops:
                Mx = (S @ y).reshape(d, d) / sc
                w, V = np.linalg.eigh(Mx)
                worst = min(worst, w[0])
                neg = np.where(w < -1e-9)[0]
                if len(neg) == 0:
                    continue
                # one cut per negative eigenvector (at most 3 per block per round)
                for e in neg[:3]:
                    v = V[:, e]
                    g = S.T @ np.kron(v, v) / sc            # coefficient of y_T
                    row = g @ Yu                            # (1, u) coefficients
                    nr = np.abs(row).max()
                    cuts_A.append((-row[1:] / nr)[None, :]); cuts_b.append(row[0] / nr); added += 1
            if rnd % 5 == 0 or added == 0:
                print(f'  {sense} round {rnd}: n3 = {val:.3f}, worst eig {worst:.2e}, cuts {len(cuts_b)} '
                      f'({time.time() - t0:.0f}s)', flush=True)
            if added == 0:
                res[sense] = ('converged', val); break
        else:
            res[sense] = ('rounds exhausted (valid outer bound)', val)
    print(f'N = {N}:', res, flush=True)
    return res


if __name__ == '__main__':
    main(int(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 200)
