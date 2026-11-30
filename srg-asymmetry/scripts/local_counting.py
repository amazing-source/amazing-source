"""Local counting for strongly regular graphs with lambda = 1, mu = 2, i.e. srg(2N^2+1, 2N, 1, 2).

Every induced subgraph of such a graph satisfies: adjacent vertices have <= 1 common neighbour, non-adjacent
vertices have <= 2.  For each such graph type T on m vertices let y_T be its induced density (copies divided by
C(n, m)).  Every labelled copy of a type H on m-1 vertices extends by one outside vertex, and the srg axioms fix
the first and second moments of those extensions:

    sum_A |Aut T_A| y_{T_A}                     = m |Aut H| y_H
    sum_{A containing s} |Aut T_A| y_{T_A}      = m |Aut H| y_H (k - deg_H s) / (n - m + 1)
    sum_{A containing s, s'} |Aut T_A| y_{T_A}  = m |Aut H| y_H (c(s,s') - cn_H(s,s')) / (n - m + 1)

where A runs over the neighbourhoods of the new vertex in H, c = 1 for an edge and c = 2 for a non-edge (this is
where diameter 2 enters).  These are linear equalities; with y >= 0 they form an LP.

n3 (Reimbayev's count) = number of induced 'twisted quadrilaterals': a 4-cycle abcd with the lines abe and cdf,
e and f non-adjacent.  In transport language n3 = sum over edges of (N - 1 - number of flat lines).

Usage: python3 local_counting.py N M     (M = largest order of subgraphs used)
"""
import sys, itertools, time
from math import comb
from fractions import Fraction
import igraph as ig


def valid_extension(adj, m, A):
    """adj: list of neighbour bitmasks on vertices 0..m-1; A: bitmask of neighbours of the new vertex."""
    for i in range(m):
        cn_new = bin(adj[i] & A).count('1')
        if (A >> i) & 1:
            if cn_new > 1:
                return False
        elif cn_new > 2:
            return False
    # existing pairs inside A gain a common neighbour
    for i in range(m):
        if not (A >> i) & 1:
            continue
        for j in range(i + 1, m):
            if not (A >> j) & 1:
                continue
            cn = bin(adj[i] & adj[j]).count('1') + 1
            if (adj[i] >> j) & 1:
                if cn > 1:
                    return False
            elif cn > 2:
                return False
    return True


def canon(adj, m):
    edges = [(i, j) for i in range(m) for j in range(i + 1, m) if (adj[i] >> j) & 1]
    g = ig.Graph(n=m, edges=edges)
    perm = g.canonical_permutation(sh='fl')
    h = g.permute_vertices(perm)
    key = (m, tuple(sorted(tuple(sorted(e)) for e in h.get_edgelist())))
    return key, g


def build_types(M):
    types = {1: {(1, ()): ([0], 1)}}            # key -> (adjacency bitmasks, |Aut|)
    ext = {}                                   # (key of H) -> list of (A, key of T_A)
    for m in range(2, M + 1):
        types[m] = {}
        for key, (adj, _) in types[m - 1].items():
            lst = []
            for A in range(1 << (m - 1)):
                if not valid_extension(adj, m - 1, A):
                    continue
                nadj = [adj[i] | (((A >> i) & 1) << (m - 1)) for i in range(m - 1)] + [A]
                k2, g = canon(nadj, m)
                if k2 not in types[m]:
                    types[m][k2] = (nadj, g.count_automorphisms(sh='fl'))
                lst.append((A, k2))
            ext[key] = lst
    return types, ext


def twisted_quadrilateral_key():
    # a-b-c-d-a 4-cycle, e on line ab, f on line cd, e !~ f
    a, b, c, d, e, f = range(6)
    E = [(a, b), (b, c), (c, d), (d, a), (a, e), (b, e), (c, f), (d, f)]
    adj = [0] * 6
    for i, j in E:
        adj[i] |= 1 << j; adj[j] |= 1 << i
    return canon(adj, 6)[0]


def prism_key():
    a, b, c, d, e, f = range(6)
    E = [(a, b), (b, c), (c, d), (d, a), (a, e), (b, e), (c, f), (d, f), (e, f)]
    adj = [0] * 6
    for i, j in E:
        adj[i] |= 1 << j; adj[j] |= 1 << i
    return canon(adj, 6)[0]


def equations(types, ext, n, k, M):
    """Return list of (dict key->coef) with sum coef*y = 0 (exact Fractions)."""
    rows = []
    for m in range(2, M + 1):
        for key, (adj, aut) in types[m - 1].items():
            lst = ext[key]
            h = m - 1
            base = Fraction(m * aut)
            # total
            row = {}
            for A, k2 in lst:
                row[k2] = row.get(k2, 0) + types[m][k2][1]
            row[key] = row.get(key, 0) - base
            rows.append(row)
            for s in range(h):
                deg = bin(adj[s]).count('1')
                row = {}
                for A, k2 in lst:
                    if (A >> s) & 1:
                        row[k2] = row.get(k2, 0) + types[m][k2][1]
                row[key] = row.get(key, 0) - base * Fraction(k - deg, n - m + 1)
                rows.append(row)
            for s, t in itertools.combinations(range(h), 2):
                cn = bin(adj[s] & adj[t]).count('1')
                c = 1 if (adj[s] >> t) & 1 else 2
                row = {}
                for A, k2 in lst:
                    if (A >> s) & 1 and (A >> t) & 1:
                        row[k2] = row.get(k2, 0) + types[m][k2][1]
                row[key] = row.get(key, 0) - base * Fraction(c - cn, n - m + 1)
                rows.append(row)
    return rows


def solve(N, M, verbose=True):
    n, k = 2 * N * N + 1, 2 * N
    t0 = time.time()
    types, ext = build_types(M)
    allkeys = [key for m in range(1, M + 1) for key in types[m]]
    idx = {key: i for i, key in enumerate(allkeys)}
    if verbose:
        print(f'N = {N} (n = {n}, k = {k}), orders 1..{M}: types per order',
              {m: len(types[m]) for m in range(1, M + 1)}, f'({time.time() - t0:.0f}s)', flush=True)
    rows = equations(types, ext, n, k, M)
    one = (1, ())
    # exact solution space with flint
    import flint
    nv = len(allkeys)
    A = flint.fmpq_mat(len(rows) + 1, nv)
    b = flint.fmpq_mat(len(rows) + 1, 1)
    for r, row in enumerate(rows):
        for key, c in row.items():
            if c:
                A[r, idx[key]] = flint.fmpq(c.numerator, c.denominator)
    A[len(rows), idx[one]] = 1
    b[len(rows), 0] = 1
    aug = flint.fmpq_mat(len(rows) + 1, nv + 1)
    for i in range(len(rows) + 1):
        for j in range(nv):
            aug[i, j] = A[i, j]
        aug[i, nv] = b[i, 0]
    R, rank = aug.rref()
    pivots = []
    r = 0
    for j in range(nv + 1):
        if r < rank and R[r, j] != 0:
            pivots.append(j); r += 1
    consistent = nv not in pivots
    free = [j for j in range(nv) if j not in pivots]
    if verbose:
        print(f'  {len(rows)} equations, {nv} unknowns, rank {rank}, consistent: {consistent}, '
              f'free parameters: {len(free)}', flush=True)
    q6, pr = twisted_quadrilateral_key(), prism_key()
    return types, allkeys, idx, R, rank, pivots, free, consistent, q6, pr, n, k


def lp_bounds(N, M):
    types, allkeys, idx, R, rank, pivots, free, consistent, q6, pr, n, k = solve(N, M)
    if not consistent:
        print('  inconsistent: no graph'); return
    nv = len(allkeys)
    # express each variable as affine function of free variables: x_p = R[r, nv] - sum_f R[r, f] x_f
    import numpy as np
    from scipy.optimize import linprog
    F = len(free)
    fpos = {j: t for t, j in enumerate(free)}
    expr = {}
    for r, p in enumerate(pivots):
        if p == nv:
            continue
        coef = np.zeros(F)
        for j in free:
            v = R[r, j]
            if v != 0:
                coef[fpos[j]] = -float(v.p) / float(v.q)
        const = float(R[r, nv].p) / float(R[r, nv].q)
        expr[p] = (const, coef)
    for j in free:
        coef = np.zeros(F); coef[fpos[j]] = 1.0
        expr[j] = (0.0, coef)
    # constraints y >= 0  ->  -coef . x <= const
    A_ub = np.array([-expr[j][1] for j in range(nv)])
    b_ub = np.array([expr[j][0] for j in range(nv)])
    scale = comb(n, 6)
    out = {}
    for name, key in (('twisted quadrilaterals n3', q6), ('prisms', pr)):
        j = idx[key]
        const, coef = expr[j]
        if not coef.any():
            print(f'  {name}: determined, = {const * scale:.4f}'); out[name] = (const * scale,) * 2; continue
        res_max = linprog(-coef, A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)] * F, method='highs')
        res_min = linprog(coef, A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)] * F, method='highs')
        mx = (const - res_max.fun) * scale if res_max.status == 0 else None
        mn = (const + res_min.fun) * scale if res_min.status == 0 else None
        print(f'  {name}: LP range [{mn}, {mx}]  (status {res_min.status}, {res_max.status})', flush=True)
        out[name] = (mn, mx)
    return out


if __name__ == '__main__':
    N = int(sys.argv[1]); M = int(sys.argv[2])
    lp_bounds(N, M)
