"""Cutting-plane solution of the finite-n flag SDP of flag_sdp.py (few free parameters, large PSD blocks).

Maximise / minimise n3 over the free parameters subject to
    y >= 0 (all induced densities up to order M)  and  M_sigma(p) PSD (all blocks),
by Kelley's method: solve an LP, add the cut v^T M_sigma(p) v >= 0 for every eigenvector v of a negative
eigenvalue, repeat.  Every LP value is a valid outer bound; at termination all blocks are PSD to tolerance.
Usage: python3 flag_cuts.py N M [blocks.pkl]
"""
import sys, os, pickle, time
from math import comb
import numpy as np
from scipy.optimize import linprog
import flag_sdp as fs


def solve(N, M, cache=None, tol=1e-9, max_rounds=400):
    types, allkeys, idx, const, lin, q6, pr, n, k = fs.affine_maps(N, M)
    F = lin.shape[1]
    if cache and os.path.exists(cache):
        blocks = pickle.load(open(cache, 'rb'))
    else:
        blocks = fs.blocks_affine(types, M, idx, const, lin, n)
        if cache:
            pickle.dump(blocks, open(cache, 'wb'))
    # rescale parameters to the LP bounding box: p = lo + span * u
    lo = np.zeros(F); hi = np.zeros(F)
    for i in range(F):
        c = np.zeros(F); c[i] = 1
        lo[i] = linprog(c, A_ub=-lin, b_ub=const, bounds=[(None, None)] * F, method='highs').fun
        hi[i] = -linprog(-c, A_ub=-lin, b_ub=const, bounds=[(None, None)] * F, method='highs').fun
    span = np.where(hi - lo > 0, hi - lo, 1.0)
    linu = lin * span; constu = const + lin @ lo
    rs = np.abs(linu).max(1) + np.abs(constu); rs[rs == 0] = 1
    A0 = -(linu / rs[:, None]); b0 = constu / rs
    blist = []
    for key, (C0, CL) in blocks.items():
        C0u = C0 + np.tensordot(lo, CL, axes=1)
        CLu = CL * span[:, None, None]
        sc = max(np.abs(C0u).max(), np.abs(CLu).max(), 1e-300)
        C0u = (C0u + C0u.T) / (2 * sc); CLu = (CLu + CLu.transpose(0, 2, 1)) / (2 * sc)
        blist.append((key, C0u, CLu))
    jq = idx[q6]
    cq = linu[jq] * comb(n, 6); dq = constu[jq] * comb(n, 6)
    results = {}
    for sense in ('max', 'min'):
        cuts_A, cuts_b = [], []
        obj = -cq if sense == 'max' else cq
        t0 = time.time()
        for rnd in range(max_rounds):
            A = np.vstack([A0] + cuts_A) if cuts_A else A0
            b = np.concatenate([b0] + [np.array(cuts_b)]) if cuts_b else b0
            r = linprog(obj, A_ub=A, b_ub=b, bounds=[(-0.5, 1.5)] * F, method='highs')
            if r.status != 0:
                results[sense] = ('LP infeasible', None); print(f'  {sense}: LP infeasible at round {rnd}', flush=True)
                break
            u = r.x
            val = dq + cq @ u
            worst = 0.0; added = 0
            for key, C0u, CLu in blist:
                Mx = C0u + np.tensordot(u, CLu, axes=1)
                w, V = np.linalg.eigh(Mx)
                for e in range(len(w)):
                    if w[e] < -tol:
                        v = V[:, e]
                        # cut: v^T (C0 + sum u_i CL_i) v >= 0  ->  -sum u_i (v^T CL_i v) <= v^T C0 v
                        g = np.array([v @ CLu[i] @ v for i in range(F)])
                        cuts_A.append(-g[None, :]); cuts_b.append(v @ C0u @ v)
                        added += 1
                    else:
                        break
                worst = min(worst, w[0])
            if rnd % 10 == 0 or added == 0:
                print(f'  {sense} round {rnd}: n3 bound {val:.4f}, worst eigenvalue {worst:.2e}, cuts {len(cuts_b)} '
                      f'({time.time() - t0:.0f}s)', flush=True)
            if added == 0:
                results[sense] = ('converged', val); break
        else:
            results[sense] = ('max rounds', val)
    return results


if __name__ == '__main__':
    N, M = int(sys.argv[1]), int(sys.argv[2])
    print(solve(N, M, sys.argv[3] if len(sys.argv) > 3 else None))
