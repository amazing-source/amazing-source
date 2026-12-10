"""Float HiGHS to propose a basis, exact (fmpq) verification of feasibility; fall back to exact simplex."""
import numpy as np, highspy
from flint import fmpq, fmpq_mat
from xsimplex import feasible as exact_feasible

def solve_hybrid(E, e, G, h, exact_fallback=True, verbose=False):
    nv = len(E[0]); mE = len(E); mG = len(G); m = mE + mG
    rows = [[fmpq(x) for x in r] for r in E + G]; rhs = [fmpq(x) for x in e + h]
    # float scaled model
    Af = np.array([[float(x) for x in r] for r in rows])
    bf = np.array([float(x) for x in rhs])
    cs = np.abs(Af).max(axis=0); cs[cs == 0] = 1
    As = Af / cs
    rs = np.abs(As).max(axis=1); rs[rs == 0] = 1
    As = As / rs[:, None]; bs = bf / rs
    H = highspy.Highs(); H.setOptionValue('output_flag', False)
    H.setOptionValue('presolve', 'off')
    inf = highspy.kHighsInf
    for j in range(nv): H.addVar(0.0, inf)
    for i in range(m):
        lo = bs[i]; up = bs[i] if i < mE else inf
        idx = np.nonzero(As[i])[0].astype(np.int32)
        H.addRow(lo, up, len(idx), idx, As[i][idx])
    H.run()
    st = H.getModelStatus()
    if verbose: print('highs status', H.modelStatusToString(st))
    if st == highspy.HighsModelStatus.kOptimal:
        B = H.getBasis()
        if len(B.row_status) != m or len(B.col_status) != nv:
            if verbose: print('no basis')
            B = None
    if st == highspy.HighsModelStatus.kOptimal and B is not None:
        colb = [j for j in range(nv) if B.col_status[j] == highspy.HighsBasisStatus.kBasic]
        rowb = [i for i in range(m) if B.row_status[i] == highspy.HighsBasisStatus.kBasic]
        if verbose: print('basis sizes', len(colb), len(rowb), m)
        if len(colb) + len(rowb) == m:
            unk = [('c', j) for j in colb] + [('r', i) for i in rowb]
            M = fmpq_mat(m, m); r_known = [fmpq(0)] * m
            # equation i: sum_j rows[i][j] y_j - r_i = 0 ; nonbasic row: r_i = rhs_i (tight); basic: unknown
            for i in range(m):
                for k, (t, j) in enumerate(unk):
                    if t == 'c': M[i, k] = rows[i][j]
                    elif j == i: M[i, k] = fmpq(-1)
                r_known[i] = rhs[i] if i not in rowb else fmpq(0)
            # nonbasic row i: sum_j rows[i][j] y_j = rhs_i ;  basic row: sum - r_i = 0 -> rhs 0
            b = fmpq_mat(m, 1, r_known)
            try:
                sol = M.solve(b)
            except Exception as ex:
                sol = None
            if sol is not None:
                ok = True
                for k, (t, j) in enumerate(unk):
                    v = sol[k, 0]
                    if t == 'c' and v < 0:
                        if verbose: print('neg',t,j,float(v))
                        ok = False; break
                    if t == 'r' and j >= mE and v < rhs[j]:
                        if verbose: print('rowviol',j,float(v),float(rhs[j]))
                        ok = False; break
                    if t == 'r' and j < mE and v != rhs[j]: ok = False; break
                if ok:
                    y = [fmpq(0)] * nv
                    for k, (t, j) in enumerate(unk):
                        if t == 'c': y[j] = sol[k, 0]
                    # full check
                    for i in range(m):
                        s = sum((rows[i][j] * y[j] for j in range(nv) if y[j] != 0), fmpq(0))
                        if i < mE: assert s == rhs[i]
                        else: assert s >= rhs[i]
                    return 'feasible(exact-verified)', y, 0
        if verbose: print('exact verify of float basis failed; falling back')
    if exact_fallback:
        return exact_feasible(E, e, G, h)
    return 'float:' + H.modelStatusToString(st), None, 0
