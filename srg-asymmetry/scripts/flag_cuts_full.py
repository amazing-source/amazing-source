"""Flag SDP for srg(2N^2+1, 2N, 1, 2) at order M with all induced densities as LP variables (no exact
parametrisation needed), solved by cutting planes.  Used for M = 9, where the exact elimination of
local_counting.py becomes too large.

Variables y_T >= 0 (all types up to order M), y_{K1} = 1, the extension identities of local_counting.py as
sparse equalities, and PSD blocks M_sigma(y) for all (sigma, s) with t + 2s <= M.
Usage: python3 flag_cuts_full.py N M [rounds]
"""
import sys, itertools, time
from math import comb
from collections import defaultdict
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog
import igraph as ig
import local_counting as lc
import flag_sdp as fs


def blocks_sparse(types, M, idx, n):
    out = {}
    plan = [(t, s) for t in range(1, M) for s in range(1, M) if t + 2 * s <= M]
    for t, s in plan:
        t0 = time.time()
        fam = {}
        for w in range(0, s + 1):
            m = t + 2 * s - w
            if m > M or m < t + s:
                continue
            fac = comb(n, m) / comb(n, t + 2 * s)
            for keyT, (adj, _) in types[m].items():
                j = idx[keyT]
                V = range(m)
                local = defaultdict(int)
                for S in itertools.combinations(V, t):
                    sub = [sum(1 << b for b, x in enumerate(S) if (adj[u] >> x) & 1) for u in S]
                    skey, g = lc.canon(sub, t)
                    radj = types[t][skey][0]
                    rg = ig.Graph(n=t, edges=[(a, b) for a in range(t) for b in range(a + 1, t) if (radj[a] >> b) & 1])
                    for iso in rg.get_isomorphisms_vf2(g):
                        inv = [0] * t
                        for x in range(t):
                            inv[iso[x]] = x
                        theta = tuple(S[inv[i]] for i in range(t))
                        rest = [x for x in V if x not in theta]
                        for U in itertools.combinations(rest, s):
                            others = [x for x in rest if x not in U]
                            for W in itertools.combinations(U, w):
                                Up = tuple(sorted(others + list(W)))
                                local[(skey, fs.flag_key(adj, theta, U), fs.flag_key(adj, theta, Up))] += 1
                for (skey, fa, fb), c in local.items():
                    fl, rows = fam.setdefault(skey, ({}, []))
                    a = fl.setdefault(fa, len(fl)); b = fl.setdefault(fb, len(fl))
                    rows.append((j, a, b, c * fac))
        for skey, (fl, rows) in fam.items():
            arr = np.array(rows, dtype=float)
            out[(skey, s)] = (len(fl), arr[:, 0].astype(np.int64), arr[:, 1].astype(np.int64),
                              arr[:, 2].astype(np.int64), arr[:, 3])
        print(f'  block family t={t}, s={s}: {len(fam)} blocks ({time.time() - t0:.0f}s)', flush=True)
    return out


def main(N, M, rounds=300):
    n, k = 2 * N * N + 1, 2 * N
    t0 = time.time()
    types, ext = lc.build_types(M)
    allkeys = [key for m in range(1, M + 1) for key in types[m]]
    idx = {key: i for i, key in enumerate(allkeys)}
    nv = len(allkeys)
    rows = lc.equations(types, ext, n, k, M)
    I, J, V = [], [], []
    for r, row in enumerate(rows):
        for key, c in row.items():
            if c:
                I.append(r); J.append(idx[key]); V.append(float(c))
    one = len(rows)
    I.append(one); J.append(idx[(1, ())]); V.append(1.0)
    Aeq = sp.csr_matrix((V, (I, J)), shape=(one + 1, nv))
    beq = np.zeros(one + 1); beq[one] = 1.0
    print(f'N = {N}, M = {M}: {nv} variables, {one + 1} equalities ({time.time() - t0:.0f}s)', flush=True)
    blocks = blocks_sparse(types, M, idx, n)
    print(f'  {len(blocks)} blocks, largest {max(b[0] for b in blocks.values())} ({time.time() - t0:.0f}s)', flush=True)
    q6 = lc.twisted_quadrilateral_key(); jq = idx[q6]
    c = np.zeros(nv); c[jq] = comb(n, 6)
    res = {}
    for sense in ('min', 'max'):
        cutsA = []; cutsb = []
        for rnd in range(rounds):
            Aub = sp.vstack(cutsA).tocsr() if cutsA else None
            bub = np.array(cutsb) if cutsb else None
            r = linprog(c if sense == 'min' else -c, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq,
                        bounds=[(0, None)] * nv, method='highs')
            if r.status != 0:
                print(f'  {sense}: LP status {r.status} ({r.message}) at round {rnd}', flush=True)
                res[sense] = ('LP status %d' % r.status, None); break
            y = r.x; val = c @ y
            added = 0; worst = 0.0
            for key, (d, Tj, a, b, v) in blocks.items():
                Mx = np.zeros((d, d))
                np.add.at(Mx, (a, b), v * y[Tj])
                Mx = (Mx + Mx.T) / 2
                sc = max(np.abs(Mx).max(), 1e-300)
                w, U = np.linalg.eigh(Mx / sc)
                worst = min(worst, w[0])
                for e in range(min(3, d)):
                    if w[e] >= -1e-10:
                        break
                    u = U[:, e]
                    # cut: sum_T y_T * (sum over entries v * u_a u_b) >= 0
                    coef = np.zeros(nv)
                    np.add.at(coef, Tj, v * u[a] * u[b])
                    nz = np.nonzero(coef)[0]
                    cutsA.append(sp.csr_matrix((-coef[nz] / np.abs(coef[nz]).max(), (np.zeros(len(nz), int), nz)),
                                               shape=(1, nv)))
                    cutsb.append(0.0); added += 1
            if rnd % 5 == 0 or added == 0:
                print(f'  {sense} round {rnd}: n3 = {val:.3f}, worst relative eigenvalue {worst:.2e}, '
                      f'cuts {len(cutsb)} ({time.time() - t0:.0f}s)', flush=True)
            if added == 0:
                res[sense] = ('converged', val); break
        else:
            res[sense] = ('rounds exhausted (valid outer bound)', val)
    print(res, flush=True)


if __name__ == '__main__':
    main(int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 300)
