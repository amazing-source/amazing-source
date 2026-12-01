"""Combined SDP for srg(99,14,1,2): the order-8 flag SDP (flag_sdp.py) and the fan-rooted moment SDP
(fan_sdp.py), linked through two quantities that both describe:
  m_A = flat rate = P[x(p,q) ~ x(p,q')] (q' the line-mate of q)  = 6 z(prism) / (99*84),
  m_C = P[x(p,q) ~ x(p',q')] (both line-mates)                    = z(H_C) / (99*42),
where z are induced counts (prism; H_C = the 7-vertex graph v; p,p',q,q'; x(p,q) ~ x(p',q')).
n3 = 4158 (1 - m_A).  Cutting planes on both families of PSD constraints.
Usage: python3 combined_sdp.py flag_blocks.pkl fan_system.pkl [rounds]
"""
import sys, os, pickle, time
from math import comb
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog
import local_counting as lc
import flag_sdp as fs
import fan_sdp as fan


def key_of(edges, m):
    adj = [0] * m
    for i, j in edges:
        adj[i] |= 1 << j; adj[j] |= 1 << i
    return lc.canon(adj, m)[0]


EXTENDED = False


def main(flag_cache, fan_cache, rounds=60):
    N, M = 7, 8
    types, allkeys, idx, const, lin, q6, pr, n, k = fs.affine_maps(N, M)
    F = lin.shape[1]
    blocks = pickle.load(open(flag_cache, 'rb')) if os.path.exists(flag_cache) else None
    if blocks is None:
        blocks = fs.blocks_affine(types, M, idx, const, lin, n); pickle.dump(blocks, open(flag_cache, 'wb'))
    # rescale flag parameters
    lo = np.zeros(F); hi = np.zeros(F)
    for i in range(F):
        c = np.zeros(F); c[i] = 1
        lo[i] = linprog(c, A_ub=-lin, b_ub=const, bounds=[(None, None)] * F, method='highs').fun
        hi[i] = -linprog(-c, A_ub=-lin, b_ub=const, bounds=[(None, None)] * F, method='highs').fun
    span = np.where(hi - lo > 0, hi - lo, 1.0)
    linu = lin * span; constu = const + lin @ lo
    blist = []
    for key, (C0, CL) in blocks.items():
        C0u = C0 + np.tensordot(lo, CL, axes=1); CLu = CL * span[:, None, None]
        sc = max(np.abs(C0u).max(), np.abs(CLu).max(), 1e-300)
        blist.append(((C0u + C0u.T) / (2 * sc), (CLu + CLu.transpose(0, 2, 1)) / (2 * sc)))
    S = fan.fan_system(N, fan_cache, verbose=False)
    nz_ = S['nv']; nvar = F + nz_
    # linking: m_A and m_C as affine functions of u
    v, p, pb, q, qb, x, y = range(7)
    kC = key_of([(v, p), (v, pb), (v, q), (v, qb), (p, pb), (q, qb), (x, p), (x, q), (y, pb), (y, qb), (x, y)], 7)
    jA, jC, jq = idx[pr], idx[kC], idx[q6]
    aA = comb(n, 6) * 6 / (99 * 84); aC = comb(n, 7) / (99 * 42)
    link_rows = []; link_b = []
    if not EXTENDED:
        for o, j, a in ((S['oflat'], jA, aA), (S['oC'], jC, aC)):
            row = np.zeros(nvar); row[:F] = -a * linu[j]; row[F + o] = 1.0
            link_rows.append(row); link_b.append(a * constu[j])
    else:
        import fan_link as fl
        labels, pairs = S['labels'], S['pairs']
        items = [('m', o, [S['mreps'][o]], int(S['msize'][o])) for o in range(S['nm'])]
        for O, (i, j) in S['yreps'].items():
            P1, P2 = pairs[i], pairs[j]
            groups = [P1] if i == j else [P1, P2]
            items.append(('y', O, groups, int(S['ysize'][O])))
        nlink = 0
        for kind, o, groups, size in items:
            nvert, edges, free, marking = fl.configuration(labels, groups)
            if nvert > M:
                continue
            row = np.zeros(nvar); rhs = 0.0
            col = F + (o if kind == 'm' else S['nm'] + o)
            row[col] = 99.0 * size
            for key, marks in fl.completions(nvert, edges, free, marking):
                j = idx[key]; zf = comb(n, key[0]) * marks
                row[:F] -= zf * linu[j]; rhs += zf * constu[j]
            # normalise
            sc = np.abs(row).max()
            link_rows.append(row / sc); link_b.append(rhs / sc); nlink += 1
        print(f'  linking equations: {nlink}', flush=True)
    Aeq = sp.vstack([sp.hstack([sp.csr_matrix((S['Aeq'].shape[0], F)), S['Aeq']]), sp.csr_matrix(np.array(link_rows))]).tocsr()
    beq = np.concatenate([S['beq'], np.array(link_b)])
    rs = np.abs(linu).max(1) + np.abs(constu); rs[rs == 0] = 1
    Aflag = sp.hstack([sp.csr_matrix(-(linu / rs[:, None])), sp.csr_matrix((linu.shape[0], nz_))])
    Afan = sp.hstack([sp.csr_matrix((S['A0'].shape[0], F)), S['A0']])
    A0 = sp.vstack([Aflag, Afan]).tocsr(); b0 = np.concatenate([constu / rs, S['b0']])
    bounds = [(-0.5, 1.5)] * F + [(0, 1)] * nz_
    cq = np.zeros(nvar); cq[:F] = linu[jq] * comb(n, 6); dq = constu[jq] * comb(n, 6)
    print(f'combined LP: {nvar} variables, {Aeq.shape[0]} equalities, {A0.shape[0]} inequalities, '
          f'{len(blist)} flag blocks + fan moment matrix', flush=True)
    res = {}
    for sense in ('min', 'max'):
        cA, cb = [], []
        t0 = time.time()
        for rnd in range(rounds):
            A = sp.vstack([A0] + cA).tocsr() if cA else A0
            b = np.concatenate([b0, np.array(cb)]) if cb else b0
            r = linprog(cq if sense == 'min' else -cq, A_ub=A, b_ub=b, A_eq=Aeq, b_eq=beq, bounds=bounds, method='highs')
            if r.status != 0:
                print(f'  {sense}: LP status {r.status} ({r.message}) at round {rnd}', flush=True)
                res[sense] = ('LP status %d' % r.status, None); break
            X = r.x; u = X[:F]; z = X[F:]
            val = dq + cq @ X
            added = 0; wflag = 0.0
            for C0u, CLu in blist:
                w, V = np.linalg.eigh(C0u + np.tensordot(u, CLu, axes=1))
                wflag = min(wflag, w[0])
                for e in range(len(w)):
                    if w[e] >= -1e-10:
                        break
                    vv = V[:, e]
                    g = np.array([vv @ CLu[i] @ vv for i in range(F)])
                    row = np.zeros(nvar); row[:F] = -g
                    cA.append(sp.csr_matrix(row)); cb.append(vv @ C0u @ vv); added += 1
            cuts, wfan = fan.fan_cuts(S, z)
            for nzi, coef, rhs in cuts:
                cA.append(sp.csr_matrix((coef, (np.zeros(len(nzi), int), F + nzi)), shape=(1, nvar))); cb.append(rhs)
                added += 1
            print(f'  {sense} round {rnd}: n3 = {val:.3f}, m_A = {z[S["oflat"]]:.5f}, m_C = {z[S["oC"]]:.5f}, '
                  f'flag eig {wflag:.1e}, fan eig {wfan:.1e}, cuts {len(cb)} ({time.time() - t0:.0f}s)', flush=True)
            if added == 0:
                res[sense] = ('converged', val); break
        else:
            res[sense] = ('rounds exhausted (valid outer bound)', val)
    print(res, flush=True)


if __name__ == '__main__':
    if '--extended' in sys.argv:
        EXTENDED = True; sys.argv.remove('--extended')
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 60)
