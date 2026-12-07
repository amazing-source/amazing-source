"""Order-10 linear program for the total twist n3 of srg(2N^2+1, 2N, 1, 2), solved with PDLP, polished, and checked.

Model (as in order10_lp.py): the frequencies of order <= 9 are the exact 57-parameter family of order9_exact.py
(box-rescaled, u in [0,1]^57).  Every order-10 type T gets its ordered density w_T = y_T |Aut T| / 10! >= 0.  For each
9-vertex type H the 46 extension identities read
        sum_{A valid, A contains S} w(T_A) = fac_S * w(H)(u),   |S| <= 2,
fac = 1 (S empty), (k - deg s)/(n - 9) (S = {s}), (c - cn)/(n - 9) (S = {s, t}; c = 1 for an edge, 2 otherwise).

Why the earlier attempts (order10_lp.py) reported "infeasible" even for the existing 243-vertex graph: their matrix
entries spanned about 21 orders of magnitude, and HiGHS silently drops entries below small_matrix_value (default
1e-9).  Here each w_T is scaled by an upper bound s_T = min over parents (H, A) of max_box w(H) * min(fac_S : S in A,
|S| <= 2), which follows from the identities and w >= 0; each row is divided by its largest coefficient;
small_matrix_value is lowered to 1e-12.  The entries then lie in [1e-12, 1].

Modes:  full       minimise and maximise n3;
        prismfree  feasibility of n3 = maximum: every type containing an induced prism (two disjoint lines with three
                   edges between them) has density 0;
        flat       feasibility of n3 = 0: every type containing an induced twisted quadrilateral (two disjoint lines
                   with two edges between them) has density 0.
After PDLP, the solution is polished: order-10 densities below 1e-9 (scaled) are set to 0, and the minimum-norm
correction that makes every identity and every active order-9 constraint hold is found with LSQR.  Both the raw and
the polished point are then checked in the original units: every identity relative to the size of its parent's
density, the order-9 densities, and the signs of the order-10 densities.  (The box on u and the bounds s_T are implied
by the other constraints and are not part of the feasibility question.)
Usage: python3 order10_pdlp.py N order9_exact.pkl types10.pkl full|prismfree|flat [save_prefix]
       (types10.pkl: pickle of local_counting.build_types(10); it is built if the file does not exist)
"""
import os
import pickle
import sys
import time
from math import comb, factorial

import highspy
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import lsqr

import local_counting as lc
import sdp_core as core
import order9_spec as o9s


def contains(adj, m, e_target):
    """True if two disjoint triangles (lines) have exactly e_target edges between them."""
    tri = [(a, b, c) for a in range(m) for b in range(a + 1, m) if (adj[a] >> b) & 1
           for c in range(b + 1, m) if (adj[a] >> c) & 1 and (adj[b] >> c) & 1]
    for i in range(len(tri)):
        for j in range(i + 1, len(tri)):
            A, B = tri[i], tri[j]
            if set(A) & set(B):
                continue
            if sum((adj[x] >> y) & 1 for x in A for y in B) == e_target:
                return True
    return False


def build(N, exact9, types10):
    t0 = time.time()
    n, k = 2 * N * N + 1, 2 * N
    if not os.path.exists(types10):
        pickle.dump(lc.build_types(10), open(types10, 'wb'))
    types, ext = pickle.load(open(types10, 'rb'))
    allkeys9 = [key for m in range(1, 10) for key in types[m]]
    Y, jq, _ = o9s.exact_Y(N, exact9, allkeys9)
    Yu, lo, span = core.box_rescale(Y)
    P = Yu.shape[1] - 1
    pos9 = {key: i for i, key in enumerate(allkeys9)}
    keys10 = list(types[10]); i10 = {key: i for i, key in enumerate(keys10)}
    rows, q, autf = [], {}, {}
    for key, (adj, aut) in types[9].items():
        h = pos9[key]
        autf[h] = aut / factorial(9)
        wrow = Yu[h] * autf[h]
        MH = max(0.0, wrow[0] + np.clip(wrow[1:], 0, None).sum())
        degf = [(k - bin(adj[s]).count('1')) / (n - 9) for s in range(9)]
        pairf = {}
        for s in range(9):
            for t in range(s + 1, 9):
                cn = bin(adj[s] & adj[t]).count('1'); c = 1 if (adj[s] >> t) & 1 else 2
                pairf[s, t] = (c - cn) / (n - 9)
        for A, k2 in ext[key]:
            S = [s for s in range(9) if (A >> s) & 1]
            qa = min([1.0] + [degf[s] for s in S] + [pairf[S[a], S[b]] for a in range(len(S))
                                                      for b in range(a + 1, len(S))])
            j = i10[k2]
            q[j] = min(q.get(j, np.inf), MH * qa)
        conds = [(None, None, 1.0)] + [(s, None, degf[s]) for s in range(9)] + \
                [(s, t, pairf[s, t]) for s in range(9) for t in range(s + 1, 9)]
        for s, t, f in conds:
            acc = {}
            for A, k2 in ext[key]:
                if (s is None or (A >> s) & 1) and (t is None or (A >> t) & 1):
                    j = i10[k2]; acc[j] = acc.get(j, 0) + 1
            rows.append((h, f * autf[h], acc))
    s10 = np.array([q.get(j, 0.0) for j in range(len(keys10))])
    print(f'N = {N}: {len(rows)} identity rows, {len(keys10)} order-10 types, {P} parameters ({time.time() - t0:.0f}s)',
          flush=True)
    return dict(n=n, Yu=Yu, P=P, jq=jq, pos9=pos9, keys10=keys10, rows=rows, s10=s10, types=types, autf=autf)


def assemble(d, mode):
    """The scaled LP: columns u (P of them) then the kept order-10 densities; rows = identities, then order-9 rows."""
    t0 = time.time()
    Yu, P, rows, s10, types = d['Yu'], d['P'], d['rows'], d['s10'], d['types']
    allkeys9 = list(d['pos9']); keys10 = d['keys10']
    if mode == 'full':
        forb9 = np.zeros(len(allkeys9), bool); forb10 = np.zeros(len(keys10), bool)
    else:
        et = 3 if mode == 'prismfree' else 2
        forb9 = np.array([key[0] >= 6 and contains(types[key[0]][key][0], key[0], et) for key in allkeys9])
        forb10 = np.array([contains(types[10][key][0], 10, et) for key in keys10])
        print(f'  {mode}: {int(forb9.sum())} forbidden types of order <= 9, {int(forb10.sum())} of order 10', flush=True)
    keep = np.where(~forb10 & (s10 > 0))[0]
    col = {j: P + c for c, j in enumerate(keep)}
    I, J, V, lo_r, up_r = [], [], [], [], []
    r = 0
    for (h, fac, acc) in rows:
        if forb9[h]:
            continue                       # w(H) = 0 and every extension of H is forbidden: 0 = 0
        w = Yu[h] * fac
        accv = {j: c for j, c in acc.items() if j in col}
        m = max(np.abs(w).max(), max((s10[j] * c for j, c in accv.items()), default=0.0))
        if m == 0:
            continue
        for j, c in accv.items():
            I.append(r); J.append(col[j]); V.append(c * s10[j] / m)
        for i in np.nonzero(w[1:])[0]:
            I.append(r); J.append(i); V.append(-w[1 + i] / m)
        lo_r.append(w[0] / m); up_r.append(w[0] / m); r += 1
    for t in range(len(allkeys9)):
        row = Yu[t]; s = np.abs(row).max()
        if s == 0:
            continue
        for i in np.nonzero(row[1:])[0]:
            I.append(r); J.append(i); V.append(row[1 + i] / s)
        lo_r.append(-row[0] / s); up_r.append(-row[0] / s if forb9[t] else np.inf); r += 1
    nv = P + len(keep)
    A = sp.csr_matrix((V, (I, J)), shape=(r, nv))
    cost = np.zeros(nv); cost[:P] = Yu[d['jq'], 1:] * comb(d['n'], 6)
    print(f'  LP: {r} rows, {nv} columns, {A.nnz} nonzeros, entries [{np.abs(A.data).min():.1e}, '
          f'{np.abs(A.data).max():.1e}] ({time.time() - t0:.0f}s)', flush=True)
    return dict(A=A, lo=np.array(lo_r), up=np.array(up_r), cost=cost, keep=keep, forb9=forb9, forb10=forb10)


def run_pdlp(L, P, sense):
    A = L['A'].tocsc(); r, nv = A.shape
    h = highspy.Highs()
    h.setOptionValue('output_flag', False)
    h.setOptionValue('small_matrix_value', 1e-12)
    h.setOptionValue('solver', 'pdlp')
    h.setOptionValue('pdlp_optimality_tolerance', 1e-9)
    h.setOptionValue('primal_feasibility_tolerance', 1e-9)
    h.setOptionValue('dual_feasibility_tolerance', 1e-9)
    h.setOptionValue('time_limit', 20000.0)
    lp = highspy.HighsLp()
    lp.num_col_ = nv; lp.num_row_ = r
    lp.col_cost_ = L['cost']
    lp.col_lower_ = np.zeros(nv); lp.col_upper_ = np.ones(nv)
    lp.row_lower_ = L['lo']; lp.row_upper_ = L['up']
    lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_ = A.indptr; lp.a_matrix_.index_ = A.indices; lp.a_matrix_.value_ = A.data
    lp.a_matrix_.num_col_ = nv; lp.a_matrix_.num_row_ = r
    h.passModel(lp)
    h.changeObjectiveSense(highspy.ObjSense.kMinimize if sense == 'min' else highspy.ObjSense.kMaximize)
    h.run()
    return h.modelStatusToString(h.getModelStatus()), np.array(h.getSolution().col_value)


def polish(L, x, P, tolx=1e-9, tolr=1e-9):
    """Densities <= tolx -> 0; minimum-norm correction of the rest so that the equality rows and the order-9 rows
    active at x (slack <= tolr) hold exactly (LSQR)."""
    A, lo, up = L['A'], L['lo'], L['up']
    x1 = x.copy()
    fix = np.zeros(len(x), bool); fix[P:] = x[P:] <= tolx
    x1[fix] = 0.0
    Ax = A @ x1
    eq = (lo == up) | (Ax - lo <= tolr)
    E = A[eq][:, ~fix]
    res = lo[eq] - E @ x1[~fix]
    out = lsqr(E, res, atol=0.0, btol=1e-16, iter_lim=20 * E.shape[1])
    x1[~fix] += out[0]
    print(f'    polish: {int(fix.sum())} densities set to 0, {int(eq.sum())} rows held, LSQR stop {out[1]} after {out[2]} iterations, '
          f'correction norm {np.linalg.norm(out[0]):.1e} (max {np.abs(out[0]).max():.1e}), scaled residual '
          f'{np.abs(res).max():.1e} -> {np.abs(E @ x1[~fix] - lo[eq]).max():.1e}', flush=True)
    return x1


def check(d, L, x, label):
    """All measures are relative to fixed scales: an order-10 density to its bound s_T, an order-<=9 density to its
    maximum over the box, an identity to the maximum over the box of its parent's density."""
    Yu, P, rows, s10, autf, n = d['Yu'], d['P'], d['rows'], d['s10'], d['autf'], d['n']
    keep, forb9 = L['keep'], L['forb9']
    u = x[:P]; xs = x[P:]
    w10 = np.zeros(len(d['keys10'])); w10[keep] = xs * s10[keep]
    y9 = Yu[:, 0] + Yu[:, 1:] @ u
    M9 = np.maximum(0.0, Yu[:, 0] + np.clip(Yu[:, 1:], 0, None).sum(1))
    live = M9 > 0
    rel9 = np.zeros_like(y9); rel9[live] = y9[live] / M9[live]
    worst = 0.0
    for (h, fac, acc) in rows:
        if forb9[h] or not live[h]:
            continue
        lhs = sum(c * w10[j] for j, c in acc.items())
        worst = max(worst, abs(lhs - fac * y9[h]) / (autf[h] * M9[h]))
    n3 = (Yu[d['jq'], 0] + Yu[d['jq'], 1:] @ u) * comb(n, 6)
    pos = xs[xs > 0]
    print(f'    {label}: n3 = {n3:.9f}; order-10 densities / bound: min {xs.min():.2e}, smallest positive '
          f'{pos.min() if len(pos) else 0:.2e}, zero {int((xs == 0).sum())}, negative {int((xs < 0).sum())}; '
          f'order-<=9 densities / max: min {rel9[live & ~forb9].min():.1e}'
          + (f', forbidden types max |value| {np.abs(rel9[forb9 & live]).max():.1e}' if forb9.any() else '')
          + f'; identities: worst residual / max parent density {worst:.1e}', flush=True)
    return n3


if __name__ == '__main__':
    N, exact9, types10, mode = int(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4]
    save = sys.argv[5] if len(sys.argv) > 5 else None
    d = build(N, exact9, types10)
    L = assemble(d, mode)
    for sense in (('min', 'max') if mode == 'full' else ('min',)):
        t1 = time.time()
        st, x = run_pdlp(L, d['P'], sense)
        print(f'  {sense if mode == "full" else "feasibility"}: PDLP status {st} ({time.time() - t1:.0f}s)', flush=True)
        check(d, L, x, 'PDLP point')
        x1 = polish(L, x, d['P'])
        check(d, L, x1, 'polished point')
        if save:
            np.save(f'{save}_{mode}_N{N}_{sense}.npy', x1)
