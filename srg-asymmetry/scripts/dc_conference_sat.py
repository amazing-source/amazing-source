"""All double-circulant conference two-graphs on p + 1 points (family of dc_conference_4vc.py) by CP-SAT,
with the 4-vertex condition and automorphism groups of their descendants.

Unknowns: a (symmetric, a_0 = 0, sum -1) and b (sum 0), +-1 sequences of length m = (p-1)/2, with
P_a(s) + P_b(s) = -2 for s = 1..m/2.  The few admissible a (|a^(w)|^2 <= p for all w) are enumerated directly,
one per multiplier orbit; for each a, CP-SAT enumerates all b (with x = (1 - b)/2, P_b(s) = m - 2 #XORs).
Equivalences used on the fly (each is a relabelling or switching of the two-graph):
  multipliers u in Z_m^* on a and b;  rotations of b (relabel the y-orbit);  b -> -b (switch on Y, swap oo, 0).
Only one representative per class is kept, so memory stays small.  Progress is printed as it goes.
Usage: python3 dc_conference_sat.py p
"""
import sys, time, itertools
from math import gcd
import numpy as np
from ortools.sat.python import cp_model
import dc_conference_4vc as dc


def admissible_a(p):
    m = (p - 1) // 2
    A = dc.sym_sequences(m, True, -1)
    P = np.abs(np.fft.fft(A, axis=1)) ** 2
    A = A[(P[:, 1:] <= p + 1e-6).all(1)]
    units = [u for u in range(1, m) if gcd(u, m) == 1]
    reps, seen = [], set()
    for a in A:
        key = min(tuple(a[(u * np.arange(m)) % m]) for u in units)
        if key not in seen:
            seen.add(key); reps.append(np.array(key))
    return reps, units


def canon_b(b, m, units):
    best = None
    idx = np.arange(m)
    for u in units:
        bu = b[(u * idx) % m]
        for eps in (1, -1):
            for t in range(m):
                key = tuple(eps * np.roll(bu, -t))
                if best is None or key < best:
                    best = key
    return best


def solve_b(p, a, units, log_every=2000, time_limit=20000):
    m = (p - 1) // 2
    Pa = [int(sum(a[i] * a[(i + s) % m] for i in range(m))) for s in range(m)]
    M = cp_model.CpModel()
    xb = [M.NewBoolVar(f'b{i}') for i in range(m)]
    M.Add(sum(xb) == m // 2)
    M.Add(xb[0] == 0)
    for s in range(1, m // 2 + 1):
        zb = []
        for i in range(m):
            z = M.NewBoolVar(f'z{s}_{i}'); M.AddBoolXOr([xb[i], xb[(i + s) % m], z.Not()]); zb.append(z)
        # P_b(s) = m - 2 sum z = -2 - P_a(s)
        M.Add(2 * sum(zb) == m + 2 + Pa[s])
    classes = {}
    count = [0]
    t0 = time.time()

    class CB(cp_model.CpSolverSolutionCallback):
        def on_solution_callback(self):
            b = np.array([1 - 2 * self.Value(v) for v in xb])
            count[0] += 1
            key = canon_b(b, m, units)
            if key not in classes:
                classes[key] = b
            if count[0] % log_every == 0:
                print(f'    {count[0]} solutions, {len(classes)} classes of b ({time.time() - t0:.0f}s)', flush=True)
    solver = cp_model.CpSolver()
    solver.parameters.enumerate_all_solutions = True
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_workers = 1
    st = solver.Solve(M, CB())
    return list(classes.values()), count[0], solver.StatusName(st)


def main(p):
    t0 = time.time()
    m = (p - 1) // 2
    reps, units = admissible_a(p)
    print(f'p = {p} (m = {m}): {len(reps)} admissible a up to multipliers', flush=True)
    seen = {}
    for ia, a in enumerate(reps):
        bs, cnt, status = solve_b(p, a, units)
        print(f'  a #{ia}: {cnt} solutions b, {len(bs)} classes, status {status} ({time.time() - t0:.0f}s)', flush=True)
        for b in bs:
            S = dc.seidel(p, a, b)
            assert (S @ S == p * np.eye(p + 1, dtype=np.int64)).all()
            c = dc.canon(dc.descendant(S, 0))
            if c in seen:
                continue
            seen[c] = (a, b)
            info = []
            for v in (0, 1, 2, 2 + m):
                D = dc.descendant(S, v)
                info.append((dc.is4vc(D), dc.aut_order(D)))
            print(f'    two-graph #{len(seen)}: 4VC/|Aut| at oo,0,x0,y0: {info}', flush=True)
    print(f'p = {p}: {len(seen)} double-circulant two-graphs in total ({time.time() - t0:.0f}s)', flush=True)


if __name__ == '__main__':
    main(int(sys.argv[1]))
