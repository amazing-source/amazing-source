"""Exact Phase-1 simplex (feasibility) with flint.fmpq.  Problem:  find y>=0 with
   E y = e (equalities), G y >= h (inequalities).  Returns ('feasible', y) or ('infeasible', farkas-info)."""
from flint import fmpq
def feasible(E, e, G, h, maxit=20000, verbose=False):
    nv = len(E[0]) if E else len(G[0])
    rows = []  # each row: (coeffs list len nv, rhs, kind) kind 'eq' or 'ge'
    for r, b in zip(E, e): rows.append((r, b, 'eq'))
    for r, b in zip(G, h): rows.append((r, b, 'ge'))
    m = len(rows)
    # columns: nv structural, then one slack per ge row, then artificials as needed
    nslack = sum(1 for r in rows if r[2] == 'ge')
    T = []; basis = []; art_rows = []
    sl = 0
    # first pass build rows with slack
    ncol = nv + nslack
    pre = []
    for (r, b, k) in rows:
        row = [fmpq(x) for x in r] + [fmpq(0)] * nslack
        rhs = fmpq(b)
        if k == 'ge':
            row[nv + sl] = fmpq(-1); sl += 1
        pre.append((row, rhs, k, (nv + sl - 1) if k == 'ge' else None))
    nart = 0
    for (row, rhs, k, sc) in pre:
        if rhs < 0:
            row = [-x for x in row]; rhs = -rhs
        if k == 'ge' and row[sc] == 1:
            basis.append(sc); art_rows.append(False)
        else:
            nart += 1; basis.append(None); art_rows.append(True)
        T.append((row, rhs))
    tot = ncol + nart
    tab = []; ai = 0
    for i, (row, rhs) in enumerate(T):
        full = row + [fmpq(0)] * nart
        if art_rows[i]:
            full[ncol + ai] = fmpq(1); basis[i] = ncol + ai; ai += 1
        tab.append(full + [rhs])
    # objective: minimise sum of artificials -> reduced cost row
    cost = [fmpq(0)] * (tot + 1)
    for i in range(m):
        if basis[i] >= ncol:
            for j in range(tot + 1):
                cost[j] -= tab[i][j]
    for j in range(ncol, tot): cost[j] += 1  # artificials' own cost 1 -> net zero in basis
    # cost row now holds reduced costs c_j - z_j ; cost[tot] = -objective
    it = 0
    while it < maxit:
        it += 1
        # entering: most negative reduced cost (Dantzig); Bland if many iterations
        ent = None
        if it < 3000:
            best = fmpq(0)
            for j in range(tot):
                if cost[j] < best: best = cost[j]; ent = j
        else:
            for j in range(tot):
                if cost[j] < 0: ent = j; break
        if ent is None: break
        # ratio test
        lv = None; bestr = None
        for i in range(m):
            a = tab[i][ent]
            if a > 0:
                r = tab[i][tot] / a
                if bestr is None or r < bestr or (r == bestr and basis[i] < basis[lv]): bestr = r; lv = i
        if lv is None: raise RuntimeError('unbounded?')
        pr = tab[lv]; pv = pr[ent]
        pr = [x / pv for x in pr]; tab[lv] = pr
        nzp = [j for j in range(tot + 1) if pr[j] != 0]
        for i in range(m):
            if i != lv:
                f = tab[i][ent]
                if f != 0:
                    row = tab[i]
                    for j in nzp: row[j] -= f * pr[j]
        f = cost[ent]
        for j in nzp: cost[j] -= f * pr[j]
        basis[lv] = ent
        if verbose and it % 50 == 0: print('it', it, float(-cost[tot]), flush=True)
    obj = -cost[tot]
    if obj == 0:
        y = [fmpq(0)] * nv
        for i in range(m):
            if basis[i] < nv: y[basis[i]] = tab[i][tot]
        return 'feasible', y, it
    return 'infeasible', float(obj), it
