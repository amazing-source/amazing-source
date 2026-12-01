"""Per-copy extendability of configurations in srg(2N^2+1, 2N, 1, 2).

For one copy of a configuration H (m vertices) let N_A be the number of outside vertices whose neighbourhood in
H is exactly A (A ranges over the attachments that keep lambda <= 1, mu <= 2).  Exactly, for every copy:
    sum_A N_A = n - m,   sum_{A ni s} N_A = k - deg_H(s),   sum_{A contains s,t} N_A = c(s,t) - cn_H(s,t),
with c = 1 for an edge and 2 for a non-edge.  If this system has no solution in nonnegative reals (or
integers), H occurs in no such graph and y_H = 0.  The order-m LP of local_counting / certify_lp9 does not
see this for m = 9 (it would need the order-10 frequencies).
Usage: python3 extendability.py N M
"""
import sys, time
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
import local_counting as lc


def system(adj, m, n, k):
    As = [A for A in range(1 << m) if lc.valid_extension(adj, m, A)]
    rows, rhs = [], []
    rows.append([1] * len(As)); rhs.append(n - m)
    for s in range(m):
        rows.append([(A >> s) & 1 for A in As]); rhs.append(k - bin(adj[s]).count('1'))
    for s in range(m):
        for t in range(s + 1, m):
            cn = bin(adj[s] & adj[t]).count('1'); c = 1 if (adj[s] >> t) & 1 else 2
            rows.append([((A >> s) & 1) & ((A >> t) & 1) for A in As]); rhs.append(c - cn)
    return As, np.array(rows, float), np.array(rhs, float)


def check(adj, m, n, k, integer=True):
    As, Aeq, b = system(adj, m, n, k)
    if (b < 0).any():
        return 'neg', 'neg'
    r = linprog(np.zeros(len(As)), A_eq=Aeq, b_eq=b, bounds=[(0, None)] * len(As), method='highs')
    real = r.status == 0
    if not real or not integer:
        return real, None
    res = milp(np.zeros(len(As)), constraints=LinearConstraint(Aeq, b, b), integrality=np.ones(len(As)),
               bounds=Bounds(0, np.inf))
    return real, res.status == 0


def main(N, M):
    n, k = 2 * N * N + 1, 2 * N
    types, ext = lc.build_types(M)
    out = {}
    t0 = time.time()
    for m in range(1, M + 1):
        bad_r = bad_i = 0
        for key, (adj, aut) in types[m].items():
            real, intg = check(adj, m, n, k)
            if real is not True:
                bad_r += 1; out[key] = 'real'
            elif intg is False:
                bad_i += 1; out[key] = 'int'
        print(f'N = {N}, order {m}: {len(types[m])} types; not extendable over R: {bad_r}; over R but not Z: {bad_i} '
              f'({time.time() - t0:.0f}s)', flush=True)
    return out


if __name__ == '__main__':
    main(int(sys.argv[1]), int(sys.argv[2]))
