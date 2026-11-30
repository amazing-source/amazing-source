"""SYMMETRY99.md: can the twist of T(7) vary from point to point?  Nonuniform twisting in the three-layer frame (q = 7).  Directions: the parabola P at every point.  Twist depends on
the layer-0 point: line L(m,n) = {(m,0), (m+n,1), (m + T_m n, 2)}, T_m = 1 + S_m, S_m chosen per m from a menu of
order-3 maps (1+S+S^2 = 0).  Menu 'scalar': S_m in {4, 2}; menu 'all': scalars and the 56 non-scalar ones.
Constraints: every layer-2 point on exactly 7 lines; lines pairwise share <= 1 point and no extra triangles
(lambda = 1); every non-adjacent pair has 0 or 2 common neighbours (mu = 2 at distance 2).  CP-SAT finds
solutions; we then test whether they are uniform (T_m constant) and count them."""
import itertools, sys, time
from ortools.sat.python import cp_model
q = 7
# usage: python3 twisted_propagation.py scalar|all [seconds]
menu_name = sys.argv[1] if len(sys.argv) > 1 else 'scalar'
def mm(A, B): return tuple(tuple(sum(A[i][l] * B[l][j] for l in range(2)) % q for j in range(2)) for i in range(2))
I2 = ((1, 0), (0, 1))
allmats = [((a, b), (c, d)) for a in range(q) for b in range(q) for c in range(q) for d in range(q)]
order3 = [S for S in allmats if mm(S, S) != I2 and all((I2[i][j] + S[i][j] + mm(S, S)[i][j]) % q == 0 for i in range(2) for j in range(2))]
scal = [S for S in order3 if S[0][1] == 0 and S[1][0] == 0 and S[0][0] == S[1][1]]
menu = scal if menu_name == 'scalar' else order3
print(f'menu {menu_name}: {len(menu)} twists', flush=True)
P = [(t, t * t % q) for t in range(q)]
pts0 = [(x, y) for x in range(q) for y in range(q)]
def add(a, b): return ((a[0] + b[0]) % q, (a[1] + b[1]) % q)
def mv(M, v): return ((M[0][0] * v[0] + M[0][1] * v[1]) % q, (M[1][0] * v[0] + M[1][1] * v[1]) % q)
V = [(m, k) for m in pts0 for k in range(3)]; vid = {v: i for i, v in enumerate(V)}; nV = len(V)
m_ = cp_model.CpModel()
choose = {(m, s): m_.NewBoolVar('') for m in pts0 for s in range(len(menu))}
for m in pts0: m_.AddExactlyOne([choose[m, s] for s in range(len(menu))])
# edge literals: list of (u, v, literal or True)
from collections import defaultdict
edge_lits = defaultdict(list)       # (u,v) sorted -> list of literals (OR)
line_of = []                        # (m, s, n) -> triangle vertices
for m in pts0:
    for n in P:
        a = vid[(m, 0)]; b = vid[(add(m, n), 1)]
        edge_lits[(min(a, b), max(a, b))].append(True)
        for s, S in enumerate(menu):
            T = tuple(tuple((I2[i][j] + S[i][j]) % q for j in range(2)) for i in range(2))
            c = vid[(add(m, mv(T, n)), 2)]
            lit = choose[m, s]
            edge_lits[(min(a, c), max(a, c))].append(lit)
            edge_lits[(min(b, c), max(b, c))].append(lit)
            line_of.append((lit, a, b, c))
# layer-2 degree: each layer-2 point on exactly 7 lines
deg2 = defaultdict(list)
for lit, a, b, c in line_of: deg2[c].append(lit)
for c in range(nV):
    if V[c][1] == 2: m_.Add(sum(deg2[c]) == 7)
# adjacency variables
A = {}
for (u, v), lits in edge_lits.items():
    if any(l is True for l in lits): A[u, v] = 1; continue
    x = m_.NewBoolVar(''); m_.AddMaxEquality(x, lits); A[u, v] = x
    # an edge may come from at most one line (lambda): at most one literal true
    m_.Add(sum(lits) <= 1)
def adj(u, v):
    return A.get((min(u, v), max(u, v)), 0)
nbrs = defaultdict(set)
for (u, v) in A: nbrs[u].add(v); nbrs[v].add(u)
ands = {}
def AND(x, y):
    xi, yi = isinstance(x, int), isinstance(y, int)
    if xi and yi: return x * y
    if xi: return y if x == 1 else 0
    if yi: return x if y == 1 else 0
    key = (min(x.Index(), y.Index()), max(x.Index(), y.Index()))
    if key not in ands:
        z = m_.NewBoolVar(''); m_.AddBoolAnd([x, y]).OnlyEnforceIf(z); m_.AddBoolOr([x.Not(), y.Not()]).OnlyEnforceIf(z.Not())
        ands[key] = z
    return ands[key]
t0 = time.time()
npairs = 0
for u in range(nV):
    for v in range(u + 1, nV):
        common = nbrs[u] & nbrs[v]
        if not common: continue
        terms = [AND(adj(u, w), adj(v, w)) for w in common]
        terms = [t for t in terms if not (isinstance(t, int) and t == 0)]
        if not terms: continue
        cnt = sum(terms); a = adj(u, v)
        # adjacent: exactly 1 common neighbour; non-adjacent: 0 or 2
        z = m_.NewBoolVar('')        # z = 1  <=>  count == 2 (when non-adjacent)
        if isinstance(a, int):
            if a == 1: m_.Add(cnt == 1)
            else: m_.Add(cnt == 2 * z)
        else:
            m_.Add(cnt == 1).OnlyEnforceIf(a)
            m_.Add(cnt == 2 * z).OnlyEnforceIf(a.Not())
        npairs += 1
print(f'model: {len(A)} potential edges, {npairs} constrained pairs, {len(ands)} products ({time.time()-t0:.0f}s)', flush=True)
# forbid the uniform solutions to see whether anything else exists
for s in range(len(menu)):
    # not all m choose s
    m_.AddBoolOr([choose[m, s].Not() for m in pts0])
solver = cp_model.CpSolver(); solver.parameters.max_time_in_seconds = float(sys.argv[2]) if len(sys.argv) > 2 else 600
solver.parameters.num_workers = 4
r = solver.Solve(m_)
print('non-uniform twist solutions:', solver.StatusName(r), f'({solver.WallTime():.0f}s)')
if r in (cp_model.OPTIMAL, cp_model.FEASIBLE):
    from collections import Counter
    print('twist distribution:', Counter(next(s for s in range(len(menu)) if solver.Value(choose[m, s])) for m in pts0))
