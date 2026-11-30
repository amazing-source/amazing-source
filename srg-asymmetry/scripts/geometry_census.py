"""SYMMETRY99.md: census of (1,2)-geometries.  Usage: python3 geometry_census.py N n_min n_max
Census of (1,2)-geometries: connected graphs, every vertex on N lines (locally N K_2), every edge in exactly one
triangle, every pair at distance 2 with exactly 2 common neighbours.  For given (N, n): vertex 0 = v, 1..2N its
neighbours (lines {1,2},{3,4},...), the next 2N(N-1) vertices are labelled by the cross pairs (forced by mu = 2),
the rest are at distance >= 3.  CP-SAT enumerates solutions; a lexicographic ordering of the vertices at distance
>= 3 (by their neighbourhoods in the labelled ball) breaks most relabelling symmetry; solutions are deduplicated by
isomorphism and their automorphism groups counted (networkx VF2)."""
import itertools, sys, time
import networkx as nx
from ortools.sat.python import cp_model
from networkx.algorithms.isomorphism import GraphMatcher
def census(N, n, max_solutions=3000, tl=900):
    nb = 1 + 2 * N + 2 * N * (N - 1)
    if n < nb: return None
    pts = [(i, a) for i in range(N) for a in range(2)]
    pid = {p: 1 + k for k, p in enumerate(pts)}
    labels = [(P, Q) for P, Q in itertools.combinations(pts, 2) if P[0] != Q[0]]
    lid = {lab: 1 + 2 * N + k for k, lab in enumerate(labels)}
    m = cp_model.CpModel()
    E = {}
    fixed = {}
    for i in range(n):
        for j in range(i + 1, n): fixed[i, j] = None
    def setf(i, j, val):
        i, j = min(i, j), max(i, j); fixed[i, j] = val
    for p in pts:
        setf(0, pid[p], 1)
    for i in range(N): setf(pid[(i, 0)], pid[(i, 1)], 1)
    for P, Q in itertools.combinations(pts, 2):
        if (P, Q) not in lid and (Q, P) not in lid and P[0] != Q[0]: pass
    for P in pts:
        for Q in pts:
            if P < Q and P[0] != Q[0]: setf(pid[P], pid[Q], 0)
    for (P, Q), w in lid.items():
        setf(0, w, 0)
        for R in pts: setf(pid[R], w, 1 if R in (P, Q) else 0)
    for u in range(1 + 2 * N, n):
        if u >= nb:
            setf(0, u, 0)
            for R in pts: setf(pid[R], u, 0)
    for (i, j), val in fixed.items():
        E[i, j] = val if val is not None else m.NewBoolVar('')
    def e(i, j): return E[min(i, j), max(i, j)]
    for u in range(n):
        m.Add(sum(e(u, w) for w in range(n) if w != u) == 2 * N)
    ands = {}
    def AND(x, y):
        xi, yi = isinstance(x, int), isinstance(y, int)
        if xi and yi: return x * y
        if xi: return y if x == 1 else 0
        if yi: return x if y == 1 else 0
        key = (min(x.Index(), y.Index()), max(x.Index(), y.Index()))
        if key not in ands:
            z = m.NewBoolVar(''); m.AddBoolAnd([x, y]).OnlyEnforceIf(z); m.AddBoolOr([x.Not(), y.Not()]).OnlyEnforceIf(z.Not())
            ands[key] = z
        return ands[key]
    for u in range(n):
        for w in range(u + 1, n):
            terms = [AND(e(u, x), e(w, x)) for x in range(n) if x not in (u, w)]
            terms = [t for t in terms if not (isinstance(t, int) and t == 0)]
            cnt = sum(terms) if terms else 0
            a = e(u, w)
            if isinstance(a, int) and a == 1:
                m.Add(cnt == 1); continue
            if isinstance(cnt, int):
                if cnt not in (0, 2): m.Add(a == 1) if not isinstance(a, int) else m.Add(m.NewConstant(0) == 1)
                continue
            z = m.NewBoolVar('')
            if isinstance(a, int):
                m.Add(cnt == 2 * z)
            else:
                m.Add(cnt == 1).OnlyEnforceIf(a); m.Add(cnt == 2 * z).OnlyEnforceIf(a.Not())
                m.Add(z == 0).OnlyEnforceIf(a)
    # every vertex beyond the ball must be connected: it must have a neighbour that is closer... enforce simply that
    # each far vertex has at least one neighbour in the ball or in an earlier far vertex (connectivity by layers)
    for u in range(nb, n):
        m.AddBoolOr([e(u, w) for w in range(1 + 2 * N, u) if not isinstance(e(u, w), int)] or [m.NewConstant(0)])
    # symmetry breaking among far vertices: lexicographic order of their adjacency to the labelled ball
    far = list(range(nb, n))
    for a, b in zip(far, far[1:]):
        va = [e(a, w) for w in range(1 + 2 * N, nb)]; vb = [e(b, w) for w in range(1 + 2 * N, nb)]
        # va >= vb lexicographically (as binary numbers)
        wts = [2 ** (len(va) - 1 - k) for k in range(len(va))]
        m.Add(sum(wt * x for wt, x in zip(wts, va)) >= sum(wt * x for wt, x in zip(wts, vb)))
    class Coll(cp_model.CpSolverSolutionCallback):
        def __init__(s):
            super().__init__(); s.sols = []
        def on_solution_callback(s):
            Gs = nx.Graph(); Gs.add_nodes_from(range(n))
            for (i, j), x in E.items():
                if (x if isinstance(x, int) else s.Value(x)) == 1: Gs.add_edge(i, j)
            s.sols.append(Gs)
            if len(s.sols) >= max_solutions: s.StopSearch()
    pre = cp_model.CpSolver(); pre.parameters.num_workers = 4; pre.parameters.max_time_in_seconds = tl
    st0 = pre.Solve(m)
    if st0 not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return pre.StatusName(st0), 0, []
    solver = cp_model.CpSolver(); solver.parameters.enumerate_all_solutions = True
    solver.parameters.max_time_in_seconds = tl
    cb = Coll(); st = solver.Solve(m, cb)
    reps = []
    for Gs in cb.sols:
        if not nx.is_connected(Gs): continue
        if any(nx.faster_could_be_isomorphic(Gs, H) and nx.is_isomorphic(Gs, H) for H in reps): continue
        reps.append(Gs)
    out = []
    for H in reps:
        cnt = sum(1 for _ in GraphMatcher(H, H).isomorphisms_iter())
        diam = nx.diameter(H)
        out.append((cnt, diam))
    return solver.StatusName(st), len(cb.sols), out
if __name__ == '__main__':
    N = int(sys.argv[1]); lo, hi = int(sys.argv[2]), int(sys.argv[3])
    for n in range(lo, hi + 1):
        t0 = time.time()
        r = census(N, n)
        if r is None: continue
        st, ns, out = r
        print(f'N = {N}, n = {n}: status {st}, labelled solutions {ns}, isomorphism classes {len(out)}: '
              f'(|Aut|, diameter) = {out}  ({time.time()-t0:.0f}s)', flush=True)
