"""Exact LP certificate at order 9 for srg(2N^2+1, 2N, 1, 2).

All 6534 induced frequencies of order <= 9 are exact affine functions of 57 parameters (9 from the exact order-8
solution, 48 order-9 frequencies; order9_exact.py).  We minimise (or maximise) n3 = C(n,6) y_q6 subject to
y_T >= 0 for every type T, find the optimal basis in floating point, and solve for the dual multipliers exactly:
    n3 - L = sum_i lambda_i y_{T_i}   (identity of affine functions of the parameters),  lambda_i >= 0,
so n3 >= L for every graph (for the max: L - n3 = sum lambda_i y_{T_i}).
Usage: python3 certify_lp9.py N exact.pkl [min|max]
"""
import sys, json, os, pickle, time
from fractions import Fraction
from math import comb
import numpy as np
import flint
from scipy.optimize import linprog
import local_counting as lc
from certify_twist import exact_affine


def exact_param(N, exact_pkl):
    E = pickle.load(open(exact_pkl, 'rb'))
    types8, allkeys8, idx8, aff, F, q6, n = exact_affine(N, 8)
    keys9 = E['keys9']; piv = E['pivots']; free = E['free']; K = E['K']; Y0 = E['Y0']
    assert E['F'] == F and not E['cons']
    nf = len(free); P = F + nf
    keys = list(allkeys8) + list(keys9)
    rows = []
    for j in range(len(allkeys8)):
        c0, cl = aff[j]
        rows.append((c0, list(cl) + [Fraction(0)] * nf))
    r9 = [None] * len(keys9)
    for i, c in enumerate(piv):
        r9[c] = (Y0[i][0], list(Y0[i][1:]) + [-x for x in K[i]])
    for jj, c in enumerate(free):
        co = [Fraction(0)] * P; co[F + jj] = Fraction(1); r9[c] = (Fraction(0), co)
    rows += r9
    return keys, rows, P, keys.index(q6), n


def main(N, exact_pkl, sense='min'):
    t0 = time.time()
    keys, rows, P, jq, n = exact_param(N, exact_pkl)
    nT = len(rows)
    Yc = np.array([[float(x) for x in co] for _, co in rows]); Y0 = np.array([float(c) for c, _ in rows])
    # LP box rescaling (floating, only to find the active set)
    rs = np.abs(Yc).max(1) + np.abs(Y0); live = rs > 0
    A_ub = -(Yc[live] / rs[live, None]); b_ub = Y0[live] / rs[live]
    lo = np.zeros(P); hi = np.zeros(P)
    for i in range(P):
        c = np.zeros(P); c[i] = 1
        lo[i] = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)] * P, method='highs').fun
        hi[i] = -linprog(-c, A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)] * P, method='highs').fun
    span = np.where(hi - lo > 1e-14, hi - lo, 1.0)
    Ycu = Yc * span; Y0u = Y0 + Yc @ lo
    rs = np.abs(Ycu).max(1) + np.abs(Y0u); live = rs > 0; rs[~live] = 1
    q0, qc = rows[jq][0] * comb(n, 6), [x * comb(n, 6) for x in rows[jq][1]]
    qcu = np.array([float(x) for x in qc]) * span; q0u = float(q0) + np.array([float(x) for x in qc]) @ lo
    sgn = 1 if sense == 'min' else -1
    r = linprog(sgn * qcu, A_ub=-(Ycu[live] / rs[live, None]), b_ub=Y0u[live] / rs[live],
                bounds=[(-0.5, 1.5)] * P, method='highs')
    val = q0u + qcu @ r.x
    print(f'N = {N}: floating order-9 LP {sense} n3 = {val:.6f} ({time.time() - t0:.0f}s)', flush=True)
    duals = np.zeros(nT); duals[live] = -r.ineqlin.marginals / rs[live]
    u = r.x
    slack = (Ycu @ u + Y0u) / rs
    order = sorted(range(nT), key=lambda j: (-duals[j], slack[j]))
    tight = [j for j in order if live[j] and (duals[j] > 1e-10 * max(duals.max(), 1e-300) or slack[j] < 1e-8)]
    target = [sgn * x for x in qc]

    def exact_try(J):
        A = flint.fmpq_mat(P, P); bvec = flint.fmpq_mat(P, 1)
        for i in range(P):
            for c, j in enumerate(J):
                x = rows[j][1][i]; A[i, c] = flint.fmpq(x.numerator, x.denominator)
            bvec[i, 0] = flint.fmpq(target[i].numerator, target[i].denominator)
        if A.rank() < P:
            return None
        lam = A.solve(bvec)
        return [Fraction(int(lam[c, 0].p), int(lam[c, 0].q)) for c in range(P)]
    J = []
    for j in tight:
        cand = J + [j]
        if np.linalg.matrix_rank(Ycu[cand], tol=1e-11) == len(cand):
            J = cand
        if len(J) == P:
            break
    print(f'  {len(tight)} tight constraints, basis of size {len(J)}', flush=True)
    lam = exact_try(J) if len(J) == P else None
    tries = 0
    while lam is not None and min(lam) < 0 and tries < 500:
        neg = min(range(P), key=lambda c: lam[c]); swapped = False
        for j in tight:
            if j in J:
                continue
            J2 = J[:neg] + [j] + J[neg + 1:]
            lam2 = exact_try(J2)
            if lam2 is not None and sum(1 for x in lam2 if x < 0) < sum(1 for x in lam if x < 0):
                J, lam, swapped = J2, lam2, True; break
        tries += 1
        if not swapped:
            break
    if lam is None or min(lam) < 0:
        print('  no nonnegative exact basis found'); return None
    # identity: sgn*(n3 - L) = sum lam_i y_i  ->  L = q0 - sgn * sum lam_i c0_i
    L = q0 - sgn * sum(l * rows[j][0] for l, j in zip(lam, J))
    ok = all(target[i] == sum(l * rows[j][1][i] for l, j in zip(lam, J)) for i in range(P))
    nz = sum(1 for l in lam if l != 0)
    print(f'  CERTIFIED: n3 {">=" if sense == "min" else "<="} {float(L):.6f} = {L}  [identity exact: {ok}; '
          f'{nz} nonzero multipliers on frequencies, all >= 0] ({time.time() - t0:.0f}s)', flush=True)
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'code99',
                       f'lp9_certificate_{N}_{sense}.json')
    json.dump({'N': N, 'n': n, 'sense': sense, 'bound': [str(L.numerator), str(L.denominator)],
               'terms': [{'type': [keys[j][0], [list(e) for e in keys[j][1]]],
                          'lambda': [str(l.numerator), str(l.denominator)]} for l, j in zip(lam, J) if l != 0]},
              open(out, 'w'))
    print('  written', os.path.normpath(out), flush=True)
    return L


if __name__ == '__main__':
    main(int(sys.argv[1]), sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else 'min')
