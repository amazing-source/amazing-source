"""SUPERSEDED by order10_pdlp.py. With default HiGHS settings this formulation reports the LP infeasible even for
N = 11 (where the 243-vertex graph is a solution): its entries span ~21 orders of magnitude and HiGHS drops entries
below small_matrix_value = 1e-9. See TWIST99.md section 7.

Order-10 LP by row generation: every subset of the order-10 identities gives a valid relaxation.

Same model as order10_lp.py (ordered densities, rigorous per-variable scaling), but only the 46 identities of
the 9-vertex types H in a working set are imposed.  Start: the 9-vertex types of the order-9 certificate and the
3x3 grid.  Each round: solve the LP, then for every excluded H measure how far its identities are from
satisfiable at the current optimum (its already-present order-10 variables fixed, the others free in [0, s_T]),
and add the most violated types.  Every reported minimum is a valid lower bound on n3.
Usage: python3 order10_rowgen.py N exact9.pkl types10.pkl lp9_certificate.json [rounds] [add_per_round]
"""
import sys, time, pickle, json
from math import comb, factorial
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog
import local_counting as lc
import sdp_core as core
import order9_spec as o9s


def main(N, exact9, types10, certfile, rounds=12, add=150):
    t0 = time.time()
    n, k = 2 * N * N + 1, 2 * N
    types, ext = pickle.load(open(types10, 'rb'))
    keys9all = [key for m in range(1, 10) for key in types[m]]
    Y, jq, _ = o9s.exact_Y(N, exact9, keys9all)
    Yu, lo, span = core.box_rescale(Y)
    P = Yu.shape[1] - 1
    pos9 = {key: i for i, key in enumerate(keys9all)}
    keys10 = list(types[10]); i10 = {key: i for i, key in enumerate(keys10)}
    H9 = list(types[9].keys())
    # identities per H (rows over order-10 indices) and scaling bounds
    bound9 = {}
    for key, (adj, aut) in types[9].items():
        row = Yu[pos9[key]] * (aut / factorial(9))
        bound9[key] = max(0.0, row[0] + np.clip(row[1:], 0, None).sum())
    s10 = np.full(len(keys10), np.inf)
    for key in H9:
        for A, k2 in ext[key]:
            j = i10[k2]; s10[j] = min(s10[j], bound9[key])
    s10[~np.isfinite(s10)] = 0.0
    zero = s10 <= 0; s10[zero] = 1.0

    def rows_of(key):
        adj, aut = types[9][key]
        lst = ext[key]
        wH = Yu[pos9[key]] * (aut / factorial(9))
        conds = [(None, None, n - 9)]
        conds += [(s, None, k - bin(adj[s]).count('1')) for s in range(9)]
        for s in range(9):
            for t in range(s + 1, 9):
                cn = bin(adj[s] & adj[t]).count('1'); c = 1 if (adj[s] >> t) & 1 else 2
                conds.append((s, t, c - cn))
        out = []
        for s, t, f in conds:
            acc = {}
            for A, k2 in lst:
                if s is not None and not (A >> s) & 1:
                    continue
                if t is not None and not (A >> t) & 1:
                    continue
                j = i10[k2]; acc[j] = acc.get(j, 0) + (n - 9)
            out.append((acc, f * wH))
        return out
    cache = {}

    def get_rows(key):
        if key not in cache:
            cache[key] = rows_of(key)
        return cache[key]
    # starting set
    cert = json.load(open(certfile))
    work = set()
    for t in cert['terms']:
        key = (t['type'][0], tuple(tuple(e) for e in t['type'][1]))
        if key[0] == 9:
            work.add(key)
    adjg = [0] * 9
    for i in range(3):
        for a in range(3):
            for b in range(a + 1, 3):
                for (x, y) in ((3 * i + a, 3 * i + b), (3 * a + i, 3 * b + i)):
                    adjg[x] |= 1 << y; adjg[y] |= 1 << x
    work.add(lc.canon(adjg, 9)[0])
    A0 = -Yu[:, 1:]; b0 = Yu[:, 0]
    rs = np.abs(A0).max(1) + np.abs(b0); live = rs > 0
    A0 = A0[live] / rs[live, None]; b0 = b0[live] / rs[live]
    cq = Yu[jq, 1:] * comb(n, 6); dq = Yu[jq, 0] * comb(n, 6)
    best = None
    for rnd in range(rounds):
        # assemble LP over the working set
        cols = {}
        I, J, V, R = [], [], [], []
        r = 0
        for key in work:
            for acc, rhs in get_rows(key):
                for j, v in acc.items():
                    c = cols.setdefault(j, len(cols)); I.append(r); J.append(c); V.append(v * s10[j])
                R.append(rhs); r += 1
        nw = len(cols)
        Aw = sp.csr_matrix((V, (I, J)), shape=(r, nw)); Rm = np.array(R)
        Aeq = sp.hstack([sp.csr_matrix(-Rm[:, 1:]), Aw]).tocsr(); beq = Rm[:, 0]
        sc = np.asarray(abs(Aeq).max(axis=1).todense()).ravel() + np.abs(beq); sc[sc == 0] = 1
        Aeq = sp.diags(1 / sc) @ Aeq; beq = beq / sc
        Aub = sp.hstack([sp.csr_matrix(A0), sp.csr_matrix((A0.shape[0], nw))]).tocsr()
        inv = {c: j for j, c in cols.items()}
        bounds = [(0, 1)] * P + [((0, 0) if zero[inv[c]] else (0, 1)) for c in range(nw)]
        c = np.concatenate([cq, np.zeros(nw)])
        t1 = time.time()
        res = linprog(c, A_ub=Aub, b_ub=b0, A_eq=Aeq, b_eq=beq, bounds=bounds, method='highs')
        if res.status != 0:
            print(f'round {rnd}: |H| = {len(work)}, LP status {res.status}: {res.message[:70]}', flush=True)
            break
        val = dq + cq @ res.x[:P]
        best = val
        print(f'round {rnd}: |H| = {len(work)}, rows {r}, order-10 variables {nw}: min n3 >= {val:.3f} '
              f'(LP {time.time() - t1:.0f}s, total {time.time() - t0:.0f}s)', flush=True)
        u = res.x[:P]; wv = {inv[cc]: res.x[P + cc] for cc in range(nw)}
        # separation: violation of each excluded H's identities with present variables fixed
        viol = []
        for key in H9:
            if key in work:
                continue
            rows = get_rows(key)
            free = sorted({j for acc, _ in rows for j in acc if j not in wv})
            fpos = {j: q for q, j in enumerate(free)}
            M = np.zeros((len(rows), len(free))); b = np.zeros(len(rows))
            for q, (acc, rhs) in enumerate(rows):
                b[q] = rhs[0] + rhs[1:] @ u
                for j, v in acc.items():
                    if j in fpos:
                        M[q, fpos[j]] += v * s10[j]
                    else:
                        b[q] -= v * s10[j] * wv[j]
            scale = max(np.abs(b).max(), 1e-300)
            if not free:
                vio = np.abs(b).sum() / scale
            else:
                # min ||M x - b||_1, 0 <= x <= 1
                m_, f_ = M.shape
                cvec = np.concatenate([np.zeros(f_), np.ones(2 * m_)])
                Aeq2 = np.hstack([M / scale, np.eye(m_), -np.eye(m_)])
                r2 = linprog(cvec, A_eq=Aeq2, b_eq=b / scale, bounds=[(0, 1)] * f_ + [(0, None)] * (2 * m_),
                             method='highs')
                vio = r2.fun if r2.status == 0 else np.inf
            if vio > 1e-7:
                viol.append((vio, key))
        viol.sort(reverse=True)
        print(f'   {len(viol)} excluded types violated; largest {viol[0][0] if viol else 0:.3e}', flush=True)
        if not viol:
            print('no excluded type is violated on its own (shared variables fixed); joint completion check:', flush=True)
            # one feasibility LP over all remaining order-10 variables and all excluded identities, with u and the
            # working-set variables fixed: if feasible, the full order-10 LP has a point with this n3
            restI, restJ, restV, restB = [], [], [], []
            rcols = {}; rr = 0
            worst_empty = 0.0; n_empty = 0
            for key in H9:
                if key in work:
                    continue
                for acc, rhs in get_rows(key):
                    b = rhs[0] + rhs[1:] @ u
                    ref = abs(rhs[0]) + np.abs(rhs[1:]) @ np.abs(u)
                    free_here = []
                    for j, v in acc.items():
                        if j in wv:
                            b -= v * s10[j] * wv[j]; ref += abs(v * s10[j] * wv[j])
                        else:
                            free_here.append((j, v))
                    if not free_here:
                        # identity with every variable already fixed: a rounding-level residual is not a violation
                        n_empty += 1
                        worst_empty = max(worst_empty, abs(b) / max(ref, 1e-300))
                        continue
                    for j, v in free_here:
                        cc = rcols.setdefault(j, len(rcols)); restI.append(rr); restJ.append(cc); restV.append(v * s10[j])
                    restB.append(b); rr += 1
            print(f'   {n_empty} excluded identities have no free variable left; worst relative residual {worst_empty:.2e}',
                  flush=True)
            Ar = sp.csr_matrix((restV, (restI, restJ)), shape=(rr, len(rcols))); br = np.array(restB)
            # pure feasibility: A x = b, 0 <= x <= 1 (zero objective)
            scr = np.asarray(abs(Ar).max(axis=1).todense()).ravel() + np.abs(br); scr[scr == 0] = 1
            Ar = (sp.diags(1 / scr) @ Ar).tocsr(); br = br / scr
            nx_ = len(rcols)
            rinv = {cc: j for j, cc in rcols.items()}
            bf = [((0, 0) if zero[rinv[cc]] else (0, 1)) for cc in range(nx_)]
            del cache
            t2 = time.time()
            rc = linprog(np.zeros(nx_), A_eq=Ar, b_eq=br, bounds=bf, method='highs-ds', options={'presolve': False, 'time_limit': 10800})
            resid = np.abs(Ar @ rc.x - br).max() if rc.status == 0 else None
            print(f'   joint completion: {nx_} variables, {rr} identities: status {rc.status} ({rc.message[:60]}), '
                  f'max scaled residual {resid} ({time.time() - t2:.0f}s)', flush=True)
            break
        for _, key in viol[:add]:
            work.add(key)
    print(f'best valid order-10 lower bound so far: n3 >= {best}', flush=True)


if __name__ == '__main__':
    a = sys.argv
    main(int(a[1]), a[2], a[3], a[4], int(a[5]) if len(a) > 5 else 12, int(a[6]) if len(a) > 6 else 150)
