"""Conference two-graphs on 2|N| points invariant under an arbitrary group N of odd order acting semiregularly
with two orbits X, Y (odd order: the action fixes a Seidel matrix).  No conference two-graph has a regular group
(FOUR_VERTEX Theorem 9.19), so two regular orbits is the closest case to the counterexample's mechanism: the
descendants at the points of one orbit are pairwise isomorphic and have trivial stabiliser in N.

Seidel matrix: S(x_g, x_h) = A(g^-1 h), S(y_g, y_h) = D(g^-1 h), S(x_g, y_h) = B(g^-1 h), with A, D symmetric
(A(z^-1) = A(z)), A(1) = D(1) = 0.  S^2 = (2|N| - 1) I reduces, by N-invariance, to
  XX: sum_g A(g)A(g^-1 h) + sum_g B(g)B(h^-1 g) = 0        (h != 1)
  YY: sum_g B(g^-1)B(g^-1 h) + sum_g D(g)D(g^-1 h) = 0     (h != 1)
  XY: sum_g A(g)B(g^-1 h) + sum_g B(g)D(g^-1 h) = 0        (all h)
CP-SAT enumerates all solutions (products of signs are XORs); descendants at x_1, y_1 are tested for the
4-vertex condition and their automorphism groups.
Usage: python3 group_torus_conference.py GROUP     (Z7:Z3, Z3^3, Heis3, Z9:Z3, Z3xZ9, Z27, Z5^2, Z25, Z21)
"""
import sys, time, itertools
import numpy as np
from ortools.sat.python import cp_model
import dc_conference_4vc as dc


def group(name):
    if name == 'Z7:Z3':
        els = [(x, y) for x in range(7) for y in range(3)]
        op = lambda a, b: ((a[0] + pow(2, a[1], 7) * b[0]) % 7, (a[1] + b[1]) % 3)
    elif name == 'Z9:Z3':
        els = [(x, y) for x in range(9) for y in range(3)]
        op = lambda a, b: ((a[0] + pow(4, a[1], 9) * b[0]) % 9, (a[1] + b[1]) % 3)
    elif name == 'Heis3':
        els = [(a, b, c) for a in range(3) for b in range(3) for c in range(3)]
        op = lambda u, v: ((u[0] + v[0]) % 3, (u[1] + v[1]) % 3, (u[2] + v[2] + u[0] * v[1]) % 3)
    elif name == 'Z3^3':
        els = [(a, b, c) for a in range(3) for b in range(3) for c in range(3)]
        op = lambda u, v: tuple((x + y) % 3 for x, y in zip(u, v))
    elif name == 'Z3xZ9':
        els = [(a, b) for a in range(3) for b in range(9)]
        op = lambda u, v: ((u[0] + v[0]) % 3, (u[1] + v[1]) % 9)
    elif name == 'Z5^2':
        els = [(a, b) for a in range(5) for b in range(5)]
        op = lambda u, v: ((u[0] + v[0]) % 5, (u[1] + v[1]) % 5)
    elif name.startswith('Z') and name[1:].isdigit():
        mm = int(name[1:]); els = [(a,) for a in range(mm)]
        op = lambda u, v: ((u[0] + v[0]) % mm,)
    else:
        raise ValueError(name)
    idx = {g: i for i, g in enumerate(els)}
    m = len(els)
    mul = np.array([[idx[op(a, b)] for b in els] for a in els])
    e = [i for i in range(m) if all(mul[i, j] == j for j in range(m))][0]
    inv = [int(np.where(mul[i] == e)[0][0]) for i in range(m)]
    return m, mul, inv, e


def main(name, max_solutions=500000):
    t0 = time.time()
    m, mul, inv, e = group(name)
    q2 = 2 * m - 1
    M = cp_model.CpModel()
    xa = [M.NewBoolVar(f'a{i}') for i in range(m)]
    xd = [M.NewBoolVar(f'd{i}') for i in range(m)]
    xb = [M.NewBoolVar(f'b{i}') for i in range(m)]
    for i in range(m):
        if i != e:
            M.Add(xa[i] == xa[inv[i]]); M.Add(xd[i] == xd[inv[i]])
    M.Add(xa[e] == 0); M.Add(xd[e] == 0)
    M.Add(xb[e] == 0)                                   # B(1) = +1 (negating B gives an equivalent two-graph)
    xor_cache = {}

    def X(u, v):
        key = (min(u.Index(), v.Index()), max(u.Index(), v.Index()))
        if key not in xor_cache:
            z = M.NewBoolVar(f'x{key}'); M.AddBoolXOr([u, v, z.Not()]); xor_cache[key] = z
        return xor_cache[key]
    for h in range(m):
        terms = []
        if h != e:
            # XX
            terms = [X(xa[g], xa[mul[inv[g], h]]) for g in range(m) if g != e and mul[inv[g], h] != e]
            terms += [X(xb[g], xb[mul[inv[h], g]]) for g in range(m)]
            M.Add(2 * sum(terms) == len(terms))
            # YY
            terms = [X(xb[inv[g]], xb[mul[inv[g], h]]) for g in range(m)]
            terms += [X(xd[g], xd[mul[inv[g], h]]) for g in range(m) if g != e and mul[inv[g], h] != e]
            M.Add(2 * sum(terms) == len(terms))
        # XY
        terms = [X(xa[g], xb[mul[inv[g], h]]) for g in range(m) if g != e]
        terms += [X(xb[g], xd[mul[inv[g], h]]) for g in range(m) if mul[inv[g], h] != e]
        M.Add(2 * sum(terms) == len(terms))
    seen = {}; count = [0]

    def seidel(a, d, b):
        S = np.zeros((2 * m, 2 * m), np.int64)
        for g in range(m):
            for hh in range(m):
                z = mul[inv[g], hh]
                S[g, hh] = a[z]; S[m + g, m + hh] = d[z]; S[g, m + hh] = b[z]; S[m + hh, g] = b[z]
        return S

    class CB(cp_model.CpSolverSolutionCallback):
        def on_solution_callback(self):
            count[0] += 1
            a = np.array([0 if i == e else 1 - 2 * self.Value(xa[i]) for i in range(m)])
            d = np.array([0 if i == e else 1 - 2 * self.Value(xd[i]) for i in range(m)])
            b = np.array([1 - 2 * self.Value(xb[i]) for i in range(m)])
            S = seidel(a, d, b)
            if not (S @ S == q2 * np.eye(2 * m, dtype=np.int64)).all():
                print('  WARNING: solution fails S^2 = (2m-1)I', flush=True); return
            c = dc.canon(dc.descendant(S, e))
            if c in seen:
                return
            cy = dc.canon(dc.descendant(S, m + e))
            if cy in seen:
                return
            seen[c] = True
            info = [(dc.is4vc(dc.descendant(S, w)), dc.aut_order(dc.descendant(S, w))) for w in (e, m + e)]
            print(f'  two-graph #{len(seen)} (after {count[0]} solutions): 4VC/|Aut| at x_1, y_1: {info} '
                  f'({time.time() - t0:.0f}s)', flush=True)
            if count[0] >= max_solutions:
                self.StopSearch()
    solver = cp_model.CpSolver()
    solver.parameters.enumerate_all_solutions = True
    solver.parameters.num_workers = 1
    solver.parameters.max_time_in_seconds = 30000
    st = solver.Solve(M, CB())
    print(f'{name} (|N| = {m}, v = {2 * m}): {count[0]} solutions, {len(seen)} two-graphs, status '
          f'{solver.StatusName(st)} ({time.time() - t0:.0f}s)', flush=True)


if __name__ == '__main__':
    main(sys.argv[1])
