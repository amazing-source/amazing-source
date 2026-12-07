"""SUPERSEDED by order10_pdlp.py. With default HiGHS settings this formulation reports the LP infeasible even for
N = 11 (where the 243-vertex graph is a solution): its entries span ~21 orders of magnitude and HiGHS drops entries
below small_matrix_value = 1e-9. See TWIST99.md section 7.

Order-10 linear program for n3 in srg(2N^2+1, 2N, 1, 2).

Frequencies of order <= 9 are the exact 57-parameter family of order9_exact.py (box-rescaled to u in [0,1]^57).
Every order-10 type T gets the variable w_T = y_T |Aut T| / 10!  >= 0 (ordered density: the probability that a
random ordered 10-tuple induces T in a fixed labelling).  In ordered densities the 46 extension identities of a
9-vertex type H read  sum_A w(T_A) = fac * w(H),  w(H) = y_H |Aut H| / 9!, fac in {1, (k-deg)/(n-9), (c-cn)/(n-9)};
multiplied by n - 9 the coefficients are integers and every value is <= 1 (no automorphism factors).  Grid domination (Lemma 1.1 of TWIST99.md) is among the consequences.  We minimise and maximise n3.
Usage: python3 order10_lp.py N exact9.pkl types10.pkl
"""
import sys, time, pickle
from math import comb
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog
import sdp_core as core
import order9_spec as o9s


def main(N, exact9, types10, method='highs-ipm'):
    t0 = time.time()
    n, k = 2 * N * N + 1, 2 * N
    types, ext = pickle.load(open(types10, 'rb'))
    allkeys9 = [key for m in range(1, 10) for key in types[m]]
    Y, jq, n_ = o9s.exact_Y(N, exact9, allkeys9)
    assert n_ == n
    Yu, lo, span = core.box_rescale(Y)
    P = Yu.shape[1] - 1
    pos9 = {key: i for i, key in enumerate(allkeys9)}
    keys10 = list(types[10]); i10 = {key: i for i, key in enumerate(keys10)}
    N10 = len(keys10)
    from math import factorial
    # Rigorous per-variable scaling: the total identity at a parent H gives w_T <= w(H)(u) for every T = T_A,
    # so s_T = min over parents H of max_{u in box} w(H)(u) bounds w_T; we use x_T = w_T / s_T in [0, 1].
    bound9 = {}
    for key, (adj, aut) in types[9].items():
        row = Yu[pos9[key]] * (aut / factorial(9))
        bound9[key] = max(0.0, row[0] + np.clip(row[1:], 0, None).sum())
    s10 = np.full(N10, np.inf)
    for key in types[9]:
        for A, k2 in ext[key]:
            j = i10[k2]; s10[j] = min(s10[j], bound9[key])
    s10[~np.isfinite(s10)] = 0.0
    fixed0 = s10 <= 0
    s10[fixed0] = 1.0
    print(f'  order-10 variables forced to 0 by a parent with zero frequency: {int(fixed0.sum())}', flush=True)
    rows_i, rows_j, rows_v = [], [], []
    rhs = []
    r = 0
    m = 10
    for key, (adj, aut) in types[9].items():
        lst = ext[key]
        yH = Yu[pos9[key]] * (aut / factorial(9))          # ordered density of H, affine in u
        conds = [(None, None, n - 9)]
        for s in range(9):
            conds.append((s, None, k - bin(adj[s]).count('1')))
        for s in range(9):
            for t in range(s + 1, 9):
                cn = bin(adj[s] & adj[t]).count('1'); c = 1 if (adj[s] >> t) & 1 else 2
                conds.append((s, t, c - cn))
        for s, t, f in conds:
            acc = {}
            for A, k2 in lst:
                if s is not None and not (A >> s) & 1:
                    continue
                if t is not None and not (A >> t) & 1:
                    continue
                j = i10[k2]; acc[j] = acc.get(j, 0) + (n - 9)
            for j, v in acc.items():
                rows_i.append(r); rows_j.append(j); rows_v.append(float(v) * s10[j])
            rhs.append(f * yH)
            r += 1
    A10 = sp.csr_matrix((rows_v, (rows_i, rows_j)), shape=(r, N10))
    B10 = np.array(rhs)                                  # r x (1+P):  A10 v = B10 @ (1, u)
    print(f'N = {N}: order-10 types {N10}, identities {r}, nnz {A10.nnz}, parameters {P} '
          f'({time.time() - t0:.0f}s)', flush=True)
    # variables x = (u, v);  equalities: A10 v - B10[:,1:] u = B10[:,0]
    Aeq = sp.hstack([sp.csr_matrix(-B10[:, 1:]), A10]).tocsr()
    beq = B10[:, 0]
    sc = np.asarray(abs(Aeq).max(axis=1).todense()).ravel() + np.abs(beq); sc[sc == 0] = 1
    Aeq = sp.diags(1 / sc) @ Aeq; beq = beq / sc
    A0 = -Yu[:, 1:]; b0 = Yu[:, 0]
    rs = np.abs(A0).max(1) + np.abs(b0); live = rs > 0
    Aub = sp.hstack([sp.csr_matrix(A0[live] / rs[live, None]), sp.csr_matrix((int(live.sum()), N10))]).tocsr()
    bub = b0[live] / rs[live]
    c = np.zeros(P + N10); c[:P] = Yu[jq, 1:] * comb(n, 6); d = Yu[jq, 0] * comb(n, 6)
    bounds = [(0, 1)] * P + [(0, 0) if fixed0[j] else (0, 1) for j in range(N10)]
    out = {}
    for sense in ('min', 'max'):
        t1 = time.time()
        res = linprog(c if sense == 'min' else -c, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq, bounds=bounds,
                      method=method)
        val = (d + c @ res.x) if res.status == 0 else None
        out[sense] = (res.status, res.message[:80], val)
        print(f'  order-10 LP {sense}: status {res.status} ({res.message[:60]}), n3 = {val} '
              f'({time.time() - t1:.0f}s)', flush=True)
        if res.status == 0:
            np.save(f'{types10}.{N}.{sense}.npy', res.x)
    return out


if __name__ == '__main__':
    main(int(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4] if len(sys.argv) > 4 else 'highs-ipm')
