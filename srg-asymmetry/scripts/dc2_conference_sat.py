"""Pure double-circulant conference two-graphs on p + 1 = 2h points (h odd) and the 4-vertex condition.

The cyclic group C_h acts semiregularly with two orbits X, Y (the nonsplit torus of PSL(2,p) does this for
Paley).  Seidel matrix S = [[A, B], [B^T, -A]], A symmetric circulant with zero diagonal, B any circulant;
S^2 = pI  <=>  P_a(s) + P_b(s) = 0 for s != 0, and (sum a)^2 + (sum b)^2 = p.  Every point has trivial
stabiliser in C_h, so unless the two-graph has extra symmetry every descendant is asymmetric, and a descendant
with the 4-vertex condition would refute Conjecture S (p prime: rigid at every prime).
Admissible a (|a^(w)|^2 <= p) are enumerated directly, one per class under multipliers and a -> -a; CP-SAT
enumerates b; solutions are reduced on the fly under multipliers, rotations and negation of b.
Usage: python3 dc2_conference_sat.py p
"""
import sys, time, itertools
from math import gcd, isqrt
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


def admissible_a(p):
    h = (p + 1) // 2; half = (h - 1) // 2
    out = []
    for bits in itertools.product((1, -1), repeat=half):
        a = np.zeros(h, np.int64)
        for i in range(1, half + 1):
            a[i] = a[h - i] = bits[i - 1]
        r = p - int(a.sum()) ** 2
        if r < 0 or isqrt(r) ** 2 != r:
            continue
        P = np.abs(np.fft.fft(a)) ** 2
        if (P[1:] <= p + 1e-6).all():
            out.append(a)
    units = [u for u in range(1, h) if gcd(u, h) == 1]
    reps, seen = [], set()
    idx = np.arange(h)
    for a in out:
        key = min(min(tuple(a[(u * idx) % h]), tuple(-a[(u * idx) % h])) for u in units)
        if key not in seen:
            seen.add(key); reps.append(np.array(key))
    return reps, units


def canon_b(b, h, units):
    best = None; idx = np.arange(h)
    for u in units:
        bu = b[(u * idx) % h]
        for eps in (1, -1):
            for t in range(h):
                key = tuple(eps * np.roll(bu, -t))
                if best is None or key < best:
                    best = key
    return best


def solve_b(p, a, units, log_every=2000, time_limit=20000):
    h = len(a)
    Pa = [int(sum(a[i] * a[(i + s) % h] for i in range(h))) for s in range(h)]
    sb = isqrt(p - int(a.sum()) ** 2)
    M = cp_model.CpModel()
    xb = [M.NewBoolVar(f'b{i}') for i in range(h)]
    M.Add(h - 2 * sum(xb) == sb)                           # sum b = +sqrt(p - (sum a)^2)  (sign by negation)
    for s in range(1, h // 2 + 1):
        zb = []
        for i in range(h):
            z = M.NewBoolVar(f'z{s}_{i}'); M.AddBoolXOr([xb[i], xb[(i + s) % h], z.Not()]); zb.append(z)
        M.Add(h - 2 * sum(zb) == -Pa[s])
    classes = {}; count = [0]; t0 = time.time()

    class CB(cp_model.CpSolverSolutionCallback):
        def on_solution_callback(self):
            b = np.array([1 - 2 * self.Value(v) for v in xb])
            count[0] += 1
            key = canon_b(b, h, units)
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
    h = (p + 1) // 2
    reps, units = admissible_a(p)
    print(f'p = {p} (h = {h}): {len(reps)} admissible a up to multipliers and sign', flush=True)
    seen = {}
    for ia, a in enumerate(reps):
        bs, cnt, status = solve_b(p, a, units)
        print(f'  a #{ia}: {cnt} solutions b, {len(bs)} classes, status {status} ({time.time() - t0:.0f}s)', flush=True)
        for b in bs:
            S = seidel2(a, b)
            assert (S @ S == p * np.eye(2 * h, dtype=np.int64)).all()
            c = dc.canon(dc.descendant(S, 0))
            if c in seen:
                continue
            forms = {dc.canon(dc.descendant(S, w)) for w in (0, h)}
            if any(f in seen for f in forms):
                continue
            seen[c] = (a, b)
            info = [(dc.is4vc(dc.descendant(S, v)), dc.aut_order(dc.descendant(S, v))) for v in (0, h)]
            print(f'    two-graph #{len(seen)}: 4VC/|Aut| at x0, y0: {info}', flush=True)
    print(f'p = {p}: {len(seen)} pure double-circulant two-graphs ({time.time() - t0:.0f}s)', flush=True)


if __name__ == '__main__':
    main(int(sys.argv[1]))
