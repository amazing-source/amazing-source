"""SUPERSEDED by order10_pdlp.py. With default HiGHS settings this formulation reports the LP infeasible even for
N = 11 (where the 243-vertex graph is a solution): its entries span ~21 orders of magnitude and HiGHS drops entries
below small_matrix_value = 1e-9. See TWIST99.md section 7.

Order-10 LP for n3 by Benders feasibility cuts (exact model of order10_lp.py, solved in pieces).

Master: min n3(u) over the order-9 family (u in [0,1]^57, y_T(u) >= 0) and the order-10 variables of a working
set of 9-vertex types W (their 46 identities each), plus accumulated cuts.
Subproblem: given the master point, are the identities of all other 9-vertex types satisfiable by the remaining
order-10 variables x in [0, 1]?  If not, HiGHS returns a dual ray y of the (row-scaled) system A x = b(u, w_W);
with g = A^T y every feasible point satisfies  sum_j min(0, g_j) <= y^T b(u, w_W) <= sum_j max(0, g_j),
which the current point violates: a valid cut, linear in (u, w_W).
When the subproblem is feasible, the master value is the value of the full order-10 LP.
Usage: python3 order10_benders.py N exact9.pkl types10.pkl lp9_certificate.json [iterations]
"""
import sys, time, pickle, json
from math import comb, factorial
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog
import highspy
import local_counting as lc
import sdp_core as core
import order9_spec as o9s


def main(N, exact9, types10, certfile, iters=200):
    t0 = time.time()
    n, k = 2 * N * N + 1, 2 * N
    types, ext = pickle.load(open(types10, 'rb'))
    keys9all = [key for m in range(1, 10) for key in types[m]]
    Y, jq, _ = o9s.exact_Y(N, exact9, keys9all)
    Yu, lo, span = core.box_rescale(Y)
    P = Yu.shape[1] - 1
    pos9 = {key: i for i, key in enumerate(keys9all)}
    keys10 = list(types[10]); i10 = {key: i for i, key in enumerate(keys10)}
    H9 = list(types[9].keys()); hidx = {key: h for h, key in enumerate(H9)}
    bound9 = np.zeros(len(H9))
    for h, key in enumerate(H9):
        adj, aut = types[9][key]
        row = Yu[pos9[key]] * (aut / factorial(9))
        bound9[h] = max(0.0, row[0] + np.clip(row[1:], 0, None).sum())
    s10 = np.full(len(keys10), np.inf)
    for h, key in enumerate(H9):
        for A, k2 in ext[key]:
            j = i10[k2]; s10[j] = min(s10[j], bound9[h])
    s10[~np.isfinite(s10)] = 0.0
    zero = s10 <= 0; s10[zero] = 1.0
    # all identity rows: row r belongs to type rowH[r]; A (rows x order-10 vars) scaled by s10; RHS affine in u
    I, J, V, RH, rowH = [], [], [], [], []
    r = 0
    for h, key in enumerate(H9):
        adj, aut = types[9][key]
        wH = Yu[pos9[key]] * (aut / factorial(9))
        conds = [(None, None, n - 9)] + [(s, None, k - bin(adj[s]).count('1')) for s in range(9)]
        for s in range(9):
            for t in range(s + 1, 9):
                cn = bin(adj[s] & adj[t]).count('1'); c = 1 if (adj[s] >> t) & 1 else 2
                conds.append((s, t, c - cn))
        for s, t, f in conds:
            acc = {}
            for A, k2 in ext[key]:
                if s is not None and not (A >> s) & 1:
                    continue
                if t is not None and not (A >> t) & 1:
                    continue
                j = i10[k2]; acc[j] = acc.get(j, 0) + (n - 9)
            for j, v in acc.items():
                I.append(r); J.append(j); V.append(v * s10[j])
            RH.append(f * wH); rowH.append(h); r += 1
    Afull = sp.csr_matrix((V, (I, J)), shape=(r, len(keys10)))
    RHm = np.array(RH); rowH = np.array(rowH)
    del I, J, V, RH
    sc = np.asarray(abs(Afull).max(axis=1).todense()).ravel() + np.abs(RHm).max(1); sc[sc == 0] = 1
    Afull = (sp.diags(1 / sc) @ Afull).tocsr(); RHm = RHm / sc[:, None]
    print(f'N = {N}: {r} identity rows, {len(keys10)} order-10 variables ({time.time() - t0:.0f}s)', flush=True)
    # working set: certificate types + grid
    cert = json.load(open(certfile))
    work = set()
    for t in cert['terms']:
        key = (t['type'][0], tuple(tuple(e) for e in t['type'][1]))
        if key[0] == 9:
            work.add(hidx[key])
    adjg = [0] * 9
    for i in range(3):
        for a in range(3):
            for b in range(a + 1, 3):
                for (x, y) in ((3 * i + a, 3 * i + b), (3 * a + i, 3 * b + i)):
                    adjg[x] |= 1 << y; adjg[y] |= 1 << x
    work.add(hidx[lc.canon(adjg, 9)[0]])
    A0 = -Yu[:, 1:]; b0 = Yu[:, 0]
    rs = np.abs(A0).max(1) + np.abs(b0); live = rs > 0
    A0 = A0[live] / rs[live, None]; b0 = b0[live] / rs[live]
    cq = Yu[jq, 1:] * comb(n, 6); dq = Yu[jq, 0] * comb(n, 6)
    cuts = []                           # (coef over u (P), dict j -> coef over working vars, rhs): coef.(u,w) <= rhs
    for it in range(iters):
        wrows = np.where(np.isin(rowH, list(work)))[0]
        Aw = Afull[wrows]
        wcols = np.unique(Aw.indices)
        cpos = {j: q for q, j in enumerate(wcols)}
        nw = len(wcols)
        Aw = Aw[:, wcols]
        Aeq = sp.hstack([sp.csr_matrix(-RHm[wrows, 1:]), Aw]).tocsr(); beq = RHm[wrows, 0]
        ub_rows = [sp.hstack([sp.csr_matrix(A0), sp.csr_matrix((A0.shape[0], nw))]).tocsr()]
        ub_b = [b0]
        for cu, cw, rhs in cuts:
            row = np.zeros(P + nw); row[:P] = cu
            ok = True
            for j, v in cw.items():
                if j in cpos:
                    row[P + cpos[j]] = v
                else:
                    ok = False
            if ok:
                ub_rows.append(sp.csr_matrix(row[None, :])); ub_b.append(np.array([rhs]))
        Aub = sp.vstack(ub_rows).tocsr(); bub = np.concatenate(ub_b)
        bounds = [(0, 1)] * P + [((0, 0) if zero[j] else (0, 1)) for j in wcols]
        res = linprog(np.concatenate([cq, np.zeros(nw)]), A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq, bounds=bounds,
                      method='highs')
        if res.status != 0:
            print(f'iter {it}: master status {res.status}: {res.message[:70]}', flush=True); break
        u = res.x[:P]; ww = res.x[P:]
        val = dq + cq @ u
        # subproblem over the remaining columns and remaining rows
        rrows = np.where(~np.isin(rowH, list(work)))[0]
        Ar = Afull[rrows]
        bfix = RHm[rrows, 0] + RHm[rrows, 1:] @ u
        # move known working columns to the right-hand side
        Ar_csc = Ar.tocsc()
        is_w = np.zeros(Ar.shape[1], bool); is_w[wcols] = True
        wvals = np.zeros(Ar.shape[1]); wvals[wcols] = ww
        bsub = bfix - Ar_csc[:, is_w] @ wvals[is_w]
        rest = np.where(~is_w & (np.diff(Ar_csc.indptr) > 0))[0]
        As = Ar_csc[:, rest].tocsc()
        h = highspy.Highs(); h.setOptionValue('output_flag', False)
        h.setOptionValue('presolve', 'off')
        h.setOptionValue('solver', 'simplex')
        h.setOptionValue('simplex_strategy', 1)          # dual simplex: fast infeasibility detection, with rays
        h.setOptionValue('time_limit', 1800.0)
        lp = highspy.HighsLp()
        lp.num_col_ = len(rest); lp.num_row_ = As.shape[0]
        lp.col_cost_ = np.zeros(len(rest))
        lp.col_lower_ = np.zeros(len(rest))
        lp.col_upper_ = np.where(zero[rest], 0.0, 1.0)
        lp.row_lower_ = bsub; lp.row_upper_ = bsub
        lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
        lp.a_matrix_.start_ = As.indptr; lp.a_matrix_.index_ = As.indices; lp.a_matrix_.value_ = As.data
        h.passModel(lp)
        h.run()
        status = h.getModelStatus()
        print(f'iter {it}: |W| = {len(work)}, master n3 >= {val:.4f} (cuts {len(cuts)}); subproblem '
              f'{h.modelStatusToString(status)} ({time.time() - t0:.0f}s)', flush=True)
        if status == highspy.HighsModelStatus.kOptimal:
            print(f'FULL ORDER-10 LP VALUE: n3 >= {val:.6f}', flush=True)
            break
        has, ray = h.getDualRay()
        if not has:
            print('  no dual ray returned; stopping', flush=True); break
        y = np.array(ray)
        g = As.T @ y
        hi = np.clip(g, 0, None) @ lp.col_upper_
        lo_ = np.clip(g, None, 0) @ lp.col_upper_
        val_y = y @ bsub
        # y^T b(u, w) with b = RH0 + RH1 u - A_ex,W w ; build linear form in (u, w_W)
        yb_u = y @ RHm[rrows, 1:]; yb_0 = y @ RHm[rrows, 0]
        Aw_part = Ar_csc[:, is_w]
        yw = Aw_part.T @ y                         # coefficient of w_j (subtracted)
        wcoef = {}
        widx = np.where(is_w)[0]
        for q, j in enumerate(widx):
            if abs(yw[q]) > 0:
                wcoef[j] = -yw[q]
        added = 0
        if val_y > hi + 1e-9 * max(1.0, abs(hi)):
            # yb_0 + yb_u.u + sum wcoef w <= hi
            cuts.append((yb_u, wcoef, hi - yb_0)); added += 1
        if val_y < lo_ - 1e-9 * max(1.0, abs(lo_)):
            cuts.append((-yb_u, {j: -v for j, v in wcoef.items()}, -(lo_ - yb_0))); added += 1
        print(f'   ray: y.b = {val_y:.3e}, admissible [{lo_:.3e}, {hi:.3e}], cuts added {added}', flush=True)
        if added == 0:
            print('  ray does not separate the current point; stopping', flush=True); break
    print(f'final: master n3 >= {val:.6f} after {it + 1} iterations ({time.time() - t0:.0f}s)', flush=True)


if __name__ == '__main__':
    a = sys.argv
    main(int(a[1]), a[2], a[3], a[4], int(a[5]) if len(a) > 5 else 200)
