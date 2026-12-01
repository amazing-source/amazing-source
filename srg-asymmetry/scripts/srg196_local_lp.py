"""Local LP at one non-neighbour u of x in a putative diamond-free srg(196,39,2,9) (PQ_NONEXISTENCE.md §8.1).

For the other 155 non-neighbours w of x, record (a, l, c): a = 1 if w ~ u, l = number of lines through x met by both,
c = number of common neighbours in N(x).  Residual lattice: M(u,w) = <y_u, y_w> = 5 - l - c (a = 1) or 9 - l - c
(a = 0), and |M| <= 3 (norm 3).  Exact counts (proved in the notes):
    sum 1 = 155, sum a = 30, sum_{a=1} [c=1] = 18, sum_{a=1} [c=0] = 12  (adjacent w have c <= 1),
    sum l = 963, sum C(l,2) = 2556, sum c = 315, sum C(c,2) = 252, sum l*c = 1971, sum_{a=1} l = 162.
The residuals of all 156 non-neighbours form a spherical 2-design in S^8 (Sum y = 0, Sum y y^T = 52 I), so for
the distribution averaged over u the Delsarte inequalities 1 + sum n_t G_k(t) >= 0 (G_k Gegenbauer for S^8,
t = M/3) hold for every k; the per-u counts above are exact, hence also hold for the average.
The LP asks whether some (averaged) distribution satisfies everything; it reports min/max of selected
quantities over the feasible region.
Usage: python3 srg196_local_lp.py
"""
import itertools
import numpy as np
from scipy.optimize import linprog
from math import comb
from scipy.special import eval_gegenbauer

D = 9                                   # residual dimension
ALPHA = (D - 2) / 2                     # Gegenbauer parameter for S^{D-1}


def G(k, t):
    return eval_gegenbauer(k, ALPHA, t) / eval_gegenbauer(k, ALPHA, 1.0)


def variables():
    out = []
    for a in (0, 1):
        for l in range(5, 10):
            for c in range(0, l + 1):
                if a == 1 and (c > 1 or l + c > 8):
                    continue
                if a == 0 and not (6 <= l + c <= 12):
                    continue
                out.append((a, l, c))
    return out


def build(kmax=10):
    V = variables(); n = len(V)
    Aeq, beq = [], []
    def row(f):
        return [f(a, l, c) for (a, l, c) in V]
    Aeq.append(row(lambda a, l, c: 1)); beq.append(155)
    Aeq.append(row(lambda a, l, c: a)); beq.append(30)
    Aeq.append(row(lambda a, l, c: a * (c == 1))); beq.append(18)
    Aeq.append(row(lambda a, l, c: l)); beq.append(963)
    Aeq.append(row(lambda a, l, c: comb(l, 2))); beq.append(2556)
    Aeq.append(row(lambda a, l, c: c)); beq.append(315)
    Aeq.append(row(lambda a, l, c: comb(c, 2))); beq.append(252)
    Aeq.append(row(lambda a, l, c: l * c)); beq.append(1971)
    Aeq.append(row(lambda a, l, c: a * l)); beq.append(162)
    Aub, bub = [], []
    M = lambda a, l, c: (5 if a else 9) - l - c
    for k in range(1, kmax + 1):          # Delsarte: -(sum n G_k(M/3)) <= 1   (k = 1, 2 are equalities for a 2-design)
        Aub.append([-G(k, M(a, l, c) / 3) for (a, l, c) in V]); bub.append(1.0)
    return V, np.array(Aeq, float), np.array(beq, float), np.array(Aub, float), np.array(bub, float)


def main():
    V, Aeq, beq, Aub, bub = build()
    M = lambda a, l, c: (5 if a else 9) - l - c
    probes = {
        'pairs with M = +3 (repeated residual)': lambda v: M(*v) == 3,
        'pairs with M = -3 (antipodal residual)': lambda v: M(*v) == -3,
        'non-adjacent with l + c in {6,7,8} (adjacency not forced)': lambda v: v[0] == 0 and 6 <= v[1] + v[2] <= 8,
        'adjacent with l = 5, c = 0': lambda v: v[0] == 1 and v[1] == 5 and v[2] == 0,
    }
    res = linprog(np.zeros(len(V)), A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * len(V), method='highs')
    print(f'{len(V)} variable types; LP feasible: {res.status == 0}')
    if res.status != 0:
        print(res.message); return
    for name, f in probes.items():
        c = np.array([1.0 if f(v) else 0.0 for v in V])
        lo = linprog(c, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * len(V), method='highs')
        hi = linprog(-c, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * len(V), method='highs')
        print(f'  {name}: between {lo.fun:.3f} and {-hi.fun:.3f}')
    # Delsarte without the lattice bound |M| <= 3 is meaningless (the residual cosines must lie in [-1, 1] anyway);
    # report also the effect of dropping the Delsarte rows
    res2 = linprog(np.zeros(len(V)), A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * len(V), method='highs')
    print('without Delsarte rows, feasible:', res2.status == 0)


if __name__ == '__main__':
    main()
