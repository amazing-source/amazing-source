"""CP-SAT model: does a graph on n vertices exist in which every pair is separated by >= t vertices?
sep(i,j) = #{k != i,j : A_ik != A_jk}.  Symmetry breaking: degrees non-decreasing, vertex 0 adjacent
to 1..d0 (relabelling), and d0 <= (n-1)/2 (complementation preserves every separation).
Optional implied constraints (proved in THEORY.md Part V): for n = 0 mod 4 and t = n/2-1 exactly n/2
vertices have even degree; for n = 2 mod 4 and t = n/2-1 the two degree-parity classes differ in size
by at least sqrt(2n).
usage: sepsat.py n t [seconds] [workers] [regular_degree or -1]
prints FOUND + adjacency rows, or INFEASIBLE / UNKNOWN.
"""
import sys, math
from ortools.sat.python import cp_model

def main():
    n, t = int(sys.argv[1]), int(sys.argv[2])
    secs = float(sys.argv[3]) if len(sys.argv) > 3 else 600
    workers = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    reg = int(sys.argv[5]) if len(sys.argv) > 5 else -1
    m = cp_model.CpModel()
    x = {}
    for i in range(n):
        for j in range(i + 1, n):
            x[i, j] = x[j, i] = m.NewBoolVar(f"x{i}_{j}")
    for i in range(n):
        for j in range(i + 1, n):
            ys = []
            for k in range(n):
                if k in (i, j): continue
                y = m.NewBoolVar("")
                m.AddBoolXOr([x[i, k], x[j, k], y.Not()])      # y = x_ik xor x_jk
                ys.append(y)
            m.Add(sum(ys) >= t)
    deg = [sum(x[i, k] for k in range(n) if k != i) for i in range(n)]
    # vertex 0 has minimum degree, is adjacent exactly to 1..d0 (x[0,j] non-increasing in j),
    # and degrees are sorted inside the neighbour block and inside the non-neighbour block
    for j in range(1, n - 1): m.AddImplication(x[0, j + 1], x[0, j])
    if reg >= 0:
        for i in range(n): m.Add(deg[i] == reg)
    else:
        for i in range(1, n): m.Add(deg[0] <= deg[i])
        m.Add(2 * deg[0] <= n - 1)
        for j in range(1, n - 1):
            # same block iff x[0,j] == x[0,j+1]
            same = m.NewBoolVar("")
            m.Add(x[0, j] == x[0, j + 1]).OnlyEnforceIf(same)
            m.Add(x[0, j] != x[0, j + 1]).OnlyEnforceIf(same.Not())
            m.Add(deg[j] <= deg[j + 1]).OnlyEnforceIf(same)
    if reg < 0 and 2 * t == n - 2 and n % 4 == 0:
        par = []
        for i in range(n):
            q = m.NewIntVar(0, n, ""); b = m.NewBoolVar("")
            m.Add(deg[i] == 2 * q + b); par.append(b)
        m.Add(sum(par) == n // 2)
    if reg < 0 and 2 * t == n - 2 and n % 4 == 2:
        par = []
        for i in range(n):
            q = m.NewIntVar(0, n, ""); b = m.NewBoolVar("")
            m.Add(deg[i] == 2 * q + b); par.append(b)
        a = sum(par); delta = math.ceil(math.sqrt(2 * n))
        side = m.NewBoolVar("")
        m.Add(2 * a - n >= delta).OnlyEnforceIf(side)
        m.Add(n - 2 * a >= delta).OnlyEnforceIf(side.Not())
    s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = secs; s.parameters.num_workers = workers
    st = s.Solve(m)
    print("STATUS", s.StatusName(st), "n", n, "t", t, "time", round(s.WallTime(), 1), flush=True)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        print("FOUND", n, t)
        for i in range(n):
            print(''.join('0' if i == j else str(s.Value(x[i, j])) for j in range(n)))

if __name__ == '__main__':
    main()
