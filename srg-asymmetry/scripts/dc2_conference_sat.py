"""Pure double-circulant conference two-graphs on p + 1 = 2h points (h odd) and the 4-vertex condition.

The cyclic group C_h acts semiregularly with two orbits X, Y (the nonsplit torus of PSL(2,p) does this for
Paley).  Seidel matrix S = [[A, B], [B^T, -A]], A symmetric circulant with zero diagonal, B any circulant;
S^2 = pI  <=>  P_a(s) + P_b(s) = 0 for s != 0 (A and B commute).  Every point has trivial stabiliser in C_h, so
if Aut(two-graph) is semiregular every descendant is asymmetric: a descendant with the 4-vertex condition
would refute Conjecture S (p prime: rigid at every prime).
Usage: python3 dc2_conference_sat.py p [max_solutions]
"""
import sys, time
import numpy as np
from ortools.sat.python import cp_model
import dc_conference_4vc as dc


def seidel2(a, b):
    h = len(a); S = np.zeros((2 * h, 2 * h), np.int64)
    for i in range(h):
        for j in range(h):
            S[i, j] = a[(j - i) % h]; S[h + i, h + j] = -a[(j - i) % h]
            S[i, h + j] = b[(j - i) % h]; S[h + j, i] = b[(j - i) % h]
    return S


def solve_all(p, max_solutions=200000, time_limit=6000):
    h = (p + 1) // 2
    M = cp_model.CpModel()
    xa = [M.NewBoolVar(f'a{i}') for i in range(h)]
    xb = [M.NewBoolVar(f'b{i}') for i in range(h)]
    M.Add(xa[0] == 0)
    for i in range(1, h):
        M.Add(xa[i] == xa[h - i])

    def xor(u, v, name):
        z = M.NewBoolVar(name); M.AddBoolXOr([u, v, z.Not()]); return z
    for s in range(1, h // 2 + 1):
        pa_terms = [(i, (i + s) % h) for i in range(h) if i != 0 and (i + s) % h != 0]
        za = [xor(xa[i], xa[j], f'za{s}_{i}') for i, j in pa_terms]
        zb = [xor(xb[i], xb[(i + s) % h], f'zb{s}_{i}') for i in range(h)]
        M.Add(len(pa_terms) - 2 * sum(za) + h - 2 * sum(zb) == 0)
    M.Add(xb[0] == 0)
    sols = []

    class CB(cp_model.CpSolverSolutionCallback):
        def on_solution_callback(self):
            a = np.array([0] + [1 - 2 * self.Value(xa[i]) for i in range(1, h)])
            b = np.array([1 - 2 * self.Value(xb[i]) for i in range(h)])
            sols.append((a, b))
            if len(sols) >= max_solutions:
                self.StopSearch()
    solver = cp_model.CpSolver()
    solver.parameters.enumerate_all_solutions = True
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_workers = 1
    st = solver.Solve(M, CB())
    return sols, solver.StatusName(st)


def main(p, max_solutions=200000):
    t0 = time.time()
    h = (p + 1) // 2
    sols, status = solve_all(p, max_solutions)
    print(f'p = {p} (h = {h}): {len(sols)} solution pairs with b_0 = +1, status {status} ({time.time() - t0:.0f}s)',
          flush=True)
    seen = {}
    for a, b in sols:
        S = seidel2(a, b)
        assert (S @ S == p * np.eye(2 * h, dtype=np.int64)).all()
        c = dc.canon(dc.descendant(S, 0))
        if c not in seen:
            seen[c] = (a, b, S)
    print(f'  {len(seen)} two-graphs up to isomorphism of the descendant at x_0 ({time.time() - t0:.0f}s)', flush=True)
    for c, (a, b, S) in seen.items():
        info = []
        for v in (0, h):
            D = dc.descendant(S, v)
            info.append((dc.is4vc(D), dc.aut_order(D)))
        print(f'  a={"".join("+" if x > 0 else ("-" if x < 0 else "0") for x in a)} '
              f'b={"".join("+" if x > 0 else "-" for x in b)}: 4VC/|Aut| at x0, y0: {info}', flush=True)


if __name__ == '__main__':
    main(int(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 200000)
