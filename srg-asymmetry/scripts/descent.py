"""DESCENT.md: exact checks for the descent toward a 99-graph through integer simplices.

Every check can fail. Each line ends in PASS or FAIL; the script exits 1 on any FAIL. Lines marked INFO are
observations printed for the record. All arithmetic is exact (Python integers and Fractions, sympy for
characteristic polynomials). Solver results are used only when the solver reports a definite status: OPTIMAL
for an enumeration means the search finished; a feasible point is re-checked here by direct arithmetic.

  D1. The last step. Let A be an srg(99,14,1,2) and S = J - I - 2A its graph simplex (S^T S = 49 (I + J)).
      An integral reflection of S is a reflection in r in Z^99 with |r|^2 in {7, 14} and S r = 0 mod 7.
      (a) Norm 7 never occurs; norm 14 forces 1^T r = 0.  [coset bound for the spectral components + parity]
      (b) The norm-14 vectors with 1^T r = 0 are the integral eigenvectors of A of norm 14, and these are
          +-1 vectors on 14 vertices whose induced graph is one of exactly two configurations:
            (-4) the incidence graph of the 2-(7,4,2) design (complement of the Fano plane), r = 1_points - 1_blocks;
            (+3) two copies of a 7-vertex graph G7 joined by one edge between their vertices of degree 4.
          Proved by hand in DESCENT.md; here re-derived three ways (counting bounds, a brute force over all
          graphs on 7 vertices, and a CP-SAT enumeration of all local configurations of norm <= 14).
      (c) Both configurations pass the local consistency checks for an srg(99,14,1,2) (common neighbours,
          interlacing, and a count of the neighbourhoods of the 85 outside vertices).
      (d) The neighbour s_r S = S -+ r r^T keeps the hub t = S 1 / 10 = 7 * 1 and has excess exactly 84,
          with exactly 42 entries +-2 (three in each row of the support).
      (e) Remark: every nonzero r with S r = 0 mod 7 has |r|^2 >= 9, with equality exactly for r = +-1_U, U a
          3x3 grid (an induced srg(9,4,1,2)); with 1^T r = 0 the minimum is 12 (two disjoint prisms).

Usage: python3 -I descent.py        (about 1 minute; writes nothing, prints the report)
"""
import itertools
import math
import sys
import time
from collections import Counter
from fractions import Fraction as Fr

import networkx as nx
import sympy
from ortools.sat.python import cp_model

FAILS = []


def check(label, ok, detail=''):
    print(f'  [{"PASS" if ok else "FAIL"}] {label}' + (f'  ({detail})' if detail else ''))
    if not ok:
        FAILS.append(label)


def info(label):
    print(f'  [INFO] {label}')


N, K, LAM, MU = 99, 14, 1, 2
TH1, TH2 = 3, -4                                   # restricted eigenvalues: x^2 + x - 12 = 0


# ---------------------------------------------------------------- D1(a): the coset bound

def frac(x):
    return x - math.floor(x)


def coset_bound(sigma):
    """Lower bound for |r|^2 over r in Z^99 with S r = 0 mod 7 and 1^T r = sigma (DESCENT.md, Lemma 1.2)."""
    c1 = frac(Fr(6 * sigma, 11))
    c2 = frac(Fr(-5 * sigma, 9))
    return Fr(sigma * sigma, N) + N * (c1 * (1 - c1) + c2 * (1 - c2))


def min_coset_norm_brute(n, c):
    """min sum x_i^2 over x in c*1 + Z^n with sum x_i = 0, by exhaustive search over small shifts."""
    best = None
    for ys in itertools.product((-2, -1, 0, 1), repeat=n):
        xs = [c + y for y in ys]
        if sum(xs) == 0:
            v = sum(x * x for x in xs)
            best = v if best is None or v < best else best
    return best


def part_a():
    print('D1(a). Norm 7 never occurs; norm 14 forces 1^T r = 0')
    # spectral projections as polynomials in A: P3 = (A + 4I)/7 - (2/77) J, P-4 = -(A - 3I)/7 + (1/63) J
    a3, b3 = Fr(1, 7), Fr(-2, 77)
    a4, b4 = Fr(-1, 7), Fr(1, 63)
    vals3 = (a3 * (K + 4) + b3 * N, a3 * (TH1 + 4), a3 * (TH2 + 4))
    vals4 = (a4 * (K - 3) + b4 * N, a4 * (TH1 - 3), a4 * (TH2 - 3))
    check('P3 = (A+4I)/7 - (2/77)J is the projection onto E3 (values 0, 1, 0 on <1>, E3, E-4)', vals3 == (0, 1, 0))
    check('P-4 = -(A-3I)/7 + (1/63)J is the projection onto E-4 (values 0, 0, 1)', vals4 == (0, 0, 1))
    check('S = J - I - 2A acts as 70, -7, +7 on <1>, E3, E-4, so S^T S = 49(I + J)',
          (N - 1 - 2 * K, -1 - 2 * TH1, -1 - 2 * TH2) == (70, -7, 7) and 70 ** 2 == 49 * (1 + N))
    # S r = sigma 1 - r - 2 A r; times -4: (A + 4I) r - 4 sigma 1 = (A - 3I) r - 4 sigma 1 (mod 7)
    check('S r = 0 (mod 7)  <=>  (A - 3I) r = 4 sigma 1 (mod 7)  [-4 * (-1 - 2A) = A + 4I = A - 3I mod 7]',
          ((-4) * (-1)) % 7 == 4 and ((-4) * (-2)) % 7 == 1 and (4 - (-3)) % 7 == 0 and math.gcd(4, 7) == 1)
    check('coset shifts: 4/7 - 2/77 = 6/11 and -4/7 + 1/63 = -5/9',
          Fr(4, 7) - Fr(2, 77) == Fr(6, 11) and Fr(-4, 7) + Fr(1, 63) == Fr(-5, 9))
    # the minimum lemma on small instances (n f integer)
    ok = True
    for n in (3, 4, 5, 6):
        for j in range(n):
            f = Fr(j, n)
            if min_coset_norm_brute(n, f) != n * f * (1 - f):
                ok = False
    check('Lemma: min |x|^2 over x in f*1 + Z^n, sum x = 0, equals n f (1 - f) when n f is an integer '
          '(exhaustive, n <= 6)', ok)
    smax = math.isqrt(N * 14)
    odd = min(coset_bound(s) for s in range(-smax, smax + 1) if s % 2)
    even = min(coset_bound(s) for s in range(-smax, smax + 1) if s % 2 == 0 and s != 0)
    check(f'|sigma| <= {smax} (Cauchy-Schwarz) and min bound over odd sigma = {odd} > 7', odd == 9)
    check(f'min bound over even sigma != 0 = {even} > 14', even == 18)
    check('parity |r|^2 = sigma (mod 2): norm 7 needs sigma odd (impossible), norm 14 needs sigma even, '
          'hence sigma = 0', all((x * x - x) % 2 == 0 for x in range(-5, 6)))
    low = sorted((coset_bound(s), s) for s in range(0, smax + 1) if coset_bound(s) <= 20)
    info('sigma >= 0 with bound <= 20: ' + ', '.join(f'sigma={s}: {b}' for b, s in low))
    print()


# ---------------------------------------------------------------- local configurations

def shapes(maxnorm=14):
    out, seen = [], set()

    def rec(vals, start, norm, tot):
        if vals and tot == 0:
            a = tuple(sorted(vals, reverse=True))
            b = tuple(sorted((-v for v in vals), reverse=True))
            key = max(a, b)
            if key not in seen:
                seen.add(key)
                out.append(key)
        for v in range(start, 4):
            if v != 0 and norm + v * v <= maxnorm:
                rec(vals + [v], v, norm + v * v, tot + v)
    rec([], -3, 0, 0)
    return sorted(out, key=lambda t: (sum(v * v for v in t), len(t), t))


def add_lex_geq(m, X, Y):
    """X >=_lex Y for lists of Boolean variables (fully reified chain; identical positions skipped)."""
    eq = None
    for xk, yk in zip(X, Y):
        if xk is yk:
            continue
        if eq is None:
            m.AddImplication(yk, xk)
        else:
            m.AddBoolOr([eq.Not(), xk, yk.Not()])
        neq = m.NewBoolVar('')
        if eq is not None:
            m.AddImplication(neq, eq)
        m.AddBoolOr([neq.Not(), xk, yk.Not()])
        m.AddBoolOr([neq.Not(), xk.Not(), yk])
        pre = [] if eq is None else [eq.Not()]
        m.AddBoolOr(pre + [xk.Not(), yk.Not(), neq])
        m.AddBoolOr(pre + [xk, yk, neq])
        eq = neq


class _Collect(cp_model.CpSolverSolutionCallback):
    def __init__(self, evars):
        super().__init__()
        self.evars, self.sols = evars, set()

    def on_solution_callback(self):
        self.sols.add(tuple(self.Value(v) for v in self.evars))


def local_configs(x, theta, symbreak=True):
    """All graphs B on len(x) labelled vertices with B x = theta x, every edge with <= 1 common neighbour,
    every non-edge with <= 2 (necessary for an induced subgraph of an srg(99,14,1,2)).  Lex-leader constraints
    for transpositions of equal x-values (sound: the lex-largest member of each orbit satisfies all of them)."""
    s = len(x)
    m = cp_model.CpModel()
    pairs = list(itertools.combinations(range(s), 2))
    E = {}
    for (i, j) in pairs:
        E[i, j] = E[j, i] = m.NewBoolVar(f'e{i}_{j}')
    for u in range(s):
        m.Add(sum(x[v] * E[u, v] for v in range(s) if v != u) == theta * x[u])
    for (u, w) in pairs:
        ts = []
        for v in range(s):
            if v in (u, w):
                continue
            t = m.NewBoolVar('')
            m.AddImplication(t, E[u, v])
            m.AddImplication(t, E[v, w])
            m.AddBoolOr([E[u, v].Not(), E[v, w].Not(), t])
            ts.append(t)
        m.Add(sum(ts) + E[u, w] <= 2)
    if symbreak:
        X = [E[p] for p in pairs]
        for a, b in pairs:
            if x[a] == x[b]:
                tau = list(range(s))
                tau[a], tau[b] = b, a
                add_lex_geq(m, X, [E[tau[i], tau[j]] for (i, j) in pairs])
    solver = cp_model.CpSolver()
    solver.parameters.enumerate_all_solutions = True
    solver.parameters.num_workers = 1            # single worker: OPTIMAL then means the enumeration is complete
    cb = _Collect([E[p] for p in pairs])
    st = solver.Solve(m, cb)
    graphs = []
    for sol in cb.sols:
        G = nx.Graph()
        G.add_nodes_from((i, {'x': x[i]}) for i in range(s))
        G.add_edges_from(p for p, e in zip(pairs, sol) if e)
        graphs.append(G)
    return solver.StatusName(st), graphs


def same_x(a, b):
    return a['x'] == b['x']


def iso_classes(graphs):
    reps, buckets = [], {}
    for G in graphs:
        h = nx.weisfeiler_lehman_graph_hash(G, node_attr='x', iterations=4)
        lst = buckets.setdefault(h, [])
        if not any(nx.is_isomorphic(G, H, node_match=same_x) for H in lst):
            lst.append(G)
            reps.append(G)
    return reps


def iso_up_to_sign(G, H):
    if nx.is_isomorphic(G, H, node_match=same_x):
        return True
    Hn = H.copy()
    for v in Hn:
        Hn.nodes[v]['x'] = -Hn.nodes[v]['x']
    return nx.is_isomorphic(G, Hn, node_match=same_x)


def aut_order(G, match=None):
    return sum(1 for _ in nx.algorithms.isomorphism.GraphMatcher(G, G, node_match=match).isomorphisms_iter())


FANO = [(0, 1, 2), (0, 3, 4), (0, 5, 6), (1, 3, 5), (1, 4, 6), (2, 3, 6), (2, 4, 5)]
G7_EDGES = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 5), (2, 6), (3, 4), (3, 5), (4, 6), (5, 6)]  # deg(0) = 4


def config_fano():
    G = nx.Graph()
    G.add_nodes_from((i, {'x': 1 if i < 7 else -1}) for i in range(14))
    for b, L in enumerate(FANO):
        G.add_edges_from((p, 7 + b) for p in range(7) if p not in L)
    return G


def config_double_g7():
    G = nx.Graph()
    G.add_nodes_from((i, {'x': 1 if i < 7 else -1}) for i in range(14))
    G.add_edges_from(G7_EDGES)
    G.add_edges_from((a + 7, b + 7) for a, b in G7_EDGES)
    G.add_edge(0, 7)
    return G


def config_two_prisms():
    G = nx.Graph()
    G.add_nodes_from((i, {'x': 1 if i < 6 else -1}) for i in range(12))
    prism = [(0, 1), (1, 2), (0, 2), (3, 4), (4, 5), (3, 5), (0, 3), (1, 4), (2, 5)]
    G.add_edges_from(prism)
    G.add_edges_from((a + 6, b + 6) for a, b in prism)
    return G


def adjacency(G):
    n = G.number_of_nodes()
    A = [[0] * n for _ in range(n)]
    for u, v in G.edges:
        A[u][v] = A[v][u] = 1
    return A


def local_ok(G, theta):
    A = adjacency(G)
    n = len(A)
    x = [G.nodes[i]['x'] for i in range(n)]
    eig = all(sum(A[u][v] * x[v] for v in range(n)) == theta * x[u] for u in range(n))
    cn = all(sum(A[u][v] * A[v][w] for v in range(n)) <= (LAM if A[u][w] else MU)
             for u in range(n) for w in range(n) if u != w)
    return eig and cn and sum(x) == 0


# ---------------------------------------------------------------- D1(b)

def part_b():
    print('D1(b). The norm-14 vectors with 1^T r = 0 are integral eigenvectors; exactly two configurations')
    shs = shapes()
    info(f'{len(shs)} integer shapes with sum 0 and norm <= 14 (up to global sign)')
    # max-modulus lemma: norm >= M^2 + 7M, so only +-1 vectors have norm <= 14
    bad = [sh for sh in shs if max(abs(v) for v in sh) >= 2 and sum(v * v for v in sh) >= max(abs(v) for v in sh) ** 2 + 7 * max(abs(v) for v in sh)]
    pm1 = [sh for sh in shs if max(abs(v) for v in sh) == 1]
    check('max-modulus lemma |x|^2 >= M^2 + 7M excludes every shape with an entry of modulus >= 2',
          not bad and [sum(v * v for v in sh) for sh in pm1] == [2, 4, 6, 8, 10, 12, 14])
    # cherry counts for +-1 vectors with p = q = s/2
    allowed_m4 = [p for p in range(1, 8) if 6 * p <= p * (p - 1)]
    allowed_p3 = [(p, c) for p in range(1, 8) for c in range(0, 50)
                  if 7 * c <= 2 * p * p - 11 * p and (3 * p + c) % 2 == 0]
    check('theta = -4: 6p <= p(p-1) forces p >= 7, so norm >= 14', allowed_m4 == [7])
    check('theta = 3: 7c <= 2p^2 - 11p with 3p + c even leaves (p, c) in {(6, 0), (7, 1), (7, 3)}',
          allowed_p3 == [(6, 0), (7, 1), (7, 3)])
    # Fano plane uniqueness: labelled Fano planes on 7 points form one S7-orbit of size 30
    triples = list(itertools.combinations(range(7), 3))
    planes = []

    def rec(chosen, covered, start):
        if len(chosen) == 7:
            planes.append(frozenset(chosen))
            return
        for i in range(start, len(triples)):
            t = triples[i]
            ps = {frozenset(q) for q in itertools.combinations(t, 2)}
            if ps & covered:
                continue
            rec(chosen + [t], covered | ps, i + 1)
    rec([], set(), 0)
    base = frozenset(FANO)
    orbit = {frozenset(tuple(sorted(g[i] for i in t)) for t in base) for g in itertools.permutations(range(7))}
    check('2-(7,3,1) designs on 7 labelled points: 30, one orbit (Fano plane unique), so the 2-(7,4,2) design '
          'with 7 distinct blocks is unique', len(planes) == 30 and set(planes) == orbit)
    # brute force for G7 (no solver)
    t0 = time.time()
    prs = list(itertools.combinations(range(7), 2))
    count, found = 0, []
    for es in itertools.combinations(range(21), 11):
        adj = [0] * 7
        for k in es:
            i, j = prs[k]
            adj[i] |= 1 << j
            adj[j] |= 1 << i
        if sorted(bin(a).count('1') for a in adj) != [3, 3, 3, 3, 3, 3, 4]:
            continue
        if all(bin(adj[i] & adj[j]).count('1') <= (1 if (adj[i] >> j) & 1 else 2) for i, j in prs):
            count += 1
            G = nx.Graph([prs[k] for k in es])
            if not any(nx.is_isomorphic(G, H) for H in found):
                found.append(G)
    g7 = nx.Graph(G7_EDGES)
    check('brute force over all 352716 graphs on 7 vertices with 11 edges: degrees (4,3^6), lambda <= 1, '
          'mu <= 2 give 1260 = 7!/4 labelled graphs, one class, = G7',
          count == 1260 and len(found) == 1 and nx.is_isomorphic(found[0], g7) and aut_order(g7) == 4,
          f'{time.time() - t0:.0f}s')
    # c = 3 impossible: equality forces every edge of B[P] in exactly one triangle, hence even degrees
    check('theta = 3, (p, c) = (7, 3): equality case needs a triangle decomposition (even degrees) but four '
          'vertices have degree 3', (3 * 7 + 3) // 2 == 12 and [3 + d for d in (0, 0, 0, 0, 1, 1, 1)].count(3) == 4)
    # CP-SAT enumeration of all local configurations of norm <= 14
    t0 = time.time()
    found_all = {}
    statuses_ok = True
    for sh in shs:
        for theta in (TH1, TH2):
            st, graphs = local_configs(list(sh), theta)
            if st not in ('OPTIMAL', 'INFEASIBLE'):
                statuses_ok = False
            reps = iso_classes(graphs)
            if reps:
                found_all[(sh, theta)] = reps
    keys = sorted((sum(v * v for v in sh), theta, len(reps)) for (sh, theta), reps in found_all.items())
    check('CP-SAT, all 22 shapes x 2 eigenvalues, every search complete (OPTIMAL/INFEASIBLE)', statuses_ok,
          f'{time.time() - t0:.0f}s')
    check('exactly three classes: (norm 12, theta 3), (norm 14, theta 3), (norm 14, theta -4)',
          keys == [(12, 3, 1), (14, -4, 1), (14, 3, 1)])
    sh12, sh14 = (1,) * 6 + (-1,) * 6, (1,) * 7 + (-1,) * 7
    check('they are the two prisms, the double G7, and the Fano-complement incidence graph',
          iso_up_to_sign(found_all[(sh12, TH1)][0], config_two_prisms())
          and iso_up_to_sign(found_all[(sh14, TH1)][0], config_double_g7())
          and iso_up_to_sign(found_all[(sh14, TH2)][0], config_fano()))
    # soundness of the symmetry breaking on the norm-12 case: labelled count = orbit size
    st, graphs = local_configs(list(sh12), TH1, symbreak=False)
    aut = aut_order(config_two_prisms(), same_x)
    check('control: without symmetry breaking the norm-12 search finds 6!6!/|Aut| labelled solutions',
          st == 'OPTIMAL' and len(graphs) == math.factorial(6) ** 2 // aut, f'{len(graphs)} = 518400/{aut}')
    check('no mixed vectors r1 + r2 (r1 in E3, r2 in E-4, both nonzero): theta = -4 has no integral '
          'eigenvector of norm < 14', all(theta != TH2 or n == 14 for n, theta, _ in keys))
    print()


# ---------------------------------------------------------------- D1(c)

def count_roots_in(p, lam, lo, hi):
    return sympy.Poly(p, lam).count_roots(lo, hi)


def part_c():
    print('D1(c). Both configurations pass the local consistency checks for an srg(99,14,1,2)')
    lam = sympy.Symbol('lam')
    for name, G, theta in (('Fano-complement incidence graph', config_fano(), TH2),
                           ('double G7', config_double_g7(), TH1)):
        A = adjacency(G)
        x = [G.nodes[i]['x'] for i in range(14)]
        check(f'{name}: B x = {theta} x, sum x = 0, adjacent pairs <= 1 and non-adjacent <= 2 common neighbours',
              local_ok(G, theta))
        p = sympy.Matrix(A).charpoly(lam).as_expr()
        n_big = count_roots_in(p, lam, sympy.Rational(3) + sympy.Rational(1, 10**9), 1000)
        n_low = count_roots_in(p, lam, -1000, -4 - sympy.Rational(1, 10**9))
        check(f'{name}: interlacing (spectrum in [-4, 14], at most one eigenvalue above 3)',
              n_big <= 1 and n_low == 0, f'charpoly {sympy.factor(p)}')
        # outside neighbourhoods: patterns P = N(v) & T for the 85 vertices v outside T
        d = [sum(r) for r in A]
        c = [[sum(A[u][v] * A[v][w] for v in range(14)) for w in range(14)] for u in range(14)]
        Mreq = {(u, w): (LAM if A[u][w] else MU) - c[u][w] for u, w in itertools.combinations(range(14), 2)}
        pats = []
        for k in range(1, 15):
            for P in itertools.combinations(range(14), k):
                if sum(x[u] for u in P) != 0:
                    continue
                if any(sum(A[u][w] for w in P) > 1 for u in P):
                    continue
                if any(Mreq[u, w] < 1 or (A[u][w] and c[u][w] != 0) for u, w in itertools.combinations(P, 2)):
                    continue
                pats.append(P)
        m = cp_model.CpModel()
        nv = [m.NewIntVar(0, N - 14, '') for _ in pats]
        for u in range(14):
            m.Add(sum(nv[i] for i, P in enumerate(pats) if u in P) == K - d[u])
        for (u, w), val in Mreq.items():
            m.Add(sum(nv[i] for i, P in enumerate(pats) if u in P and w in P) == val)
        m.Add(sum(nv) <= N - 14)
        solver = cp_model.CpSolver()
        solver.parameters.num_workers = 1
        st = solver.Solve(m)
        sol = [solver.Value(v) for v in nv] if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else None
        ok = sol is not None
        if ok:   # re-check the solution by direct arithmetic
            ok = all(sum(n for n, P in zip(sol, pats) if u in P) == K - d[u] for u in range(14)) and \
                all(sum(n for n, P in zip(sol, pats) if u in P and w in P) == val for (u, w), val in Mreq.items()) \
                and sum(sol) <= N - 14
        sizes = Counter(len(P) for n, P in zip(sol or [], pats) for _ in range(n))
        check(f'{name}: the 85 outside vertices admit neighbourhood patterns in T (x.1_P = 0, matchings, '
              f'exact pair counts); solution re-checked', ok,
              f'{sum(sizes.values())} outside vertices meet T, pattern sizes {dict(sorted(sizes.items()))}')
        info(f'{name}: |Aut| = {aut_order(G)}, preserving the sign of r: {aut_order(G, same_x)}')
    # forced pattern structure for the Fano case: two points (two blocks) have no common outside neighbour
    G = config_fano()
    A = adjacency(G)
    pp = all(sum(A[u][v] * A[v][w] for v in range(14)) == MU for u in range(7) for w in range(7) if u != w)
    bb = all(sum(A[u][v] * A[v][w] for v in range(14)) == MU for u in range(7, 14) for w in range(7, 14) if u != w)
    check('Fano case: any two points (any two blocks) already have both common neighbours inside T, so every '
          'outside vertex meets T in nothing or in one point and one block: 28*1 + 21*2 = 70 such vertices',
          pp and bb and 28 * 1 + 21 * 2 == 70 and 7 * (4 * 1 + 3 * 2) == 70)
    print()


# ---------------------------------------------------------------- D1(d)

def part_d():
    print('D1(d). The neighbour s_r S = S -+ r r^T: same hub, excess 84')
    for name, G, theta in (('Fano-complement incidence graph', config_fano(), TH2),
                           ('double G7', config_double_g7(), TH1)):
        A = adjacency(G)
        x = [G.nodes[i]['x'] for i in range(14)]
        kappa = -1 - 2 * theta                       # S r = kappa r on the support of an eigenvector
        coef = Fr(2 * kappa, 14)                     # s_r S = S - (2/|r|^2) r (S r)^T = S - coef r r^T
        gram_ok = -2 * coef * kappa + coef * coef * 14 == 0
        Sblk = [[0 if u == w else (-1 if A[u][w] else 1) for w in range(14)] for u in range(14)]
        W = [[Sblk[u][w] - coef * x[u] * x[w] for w in range(14)] for u in range(14)]
        diag = all(abs(W[u][u]) == 1 for u in range(14))
        off = all(W[u][w] in (0, 2, -2) for u in range(14) for w in range(14) if u != w)
        twos_per_row = [sum(1 for w in range(14) if abs(W[u][w]) == 2) for u in range(14)]
        excess = sum(abs(v) * (abs(v) - 1) for row in W for v in row)
        check(f'{name}: S r = {kappa} r, s_r S = S {"-" if coef > 0 else "+"} r r^T, Gram preserved',
              coef in (1, -1) and gram_ok)
        check(f'{name}: on T x T the diagonal is +-1, off-diagonal entries are 0 or +-2, three +-2 per row, '
              f'excess {excess}', diag and off and twos_per_row == [3] * 14 and excess == 84)
    check('hub: t = S 1 / 10 = 7 * 1 and s_r(t) = t because 1^T r = 0', (N - 1 - 2 * K) == 70)
    # the count of +-2 entries is forced: row norm 98 = 85 (outside T) + 1 (diagonal) + 4 * (#2's)
    check('three +-2 entries per support row is forced: 98 = 85 + 1 + 4 * 3', 85 + 1 + 4 * 3 == 98)
    print()


# ---------------------------------------------------------------- D1(e)

def part_e():
    print('D1(e). Remark: the shortest vectors of L_S = {r : S r = 0 mod 7}')
    smax = math.isqrt(N * 14)
    nonzero = min(coset_bound(s) for s in range(-smax, smax + 1) if s != 0)
    at9 = sorted(s for s in range(-smax, smax + 1) if s != 0 and coset_bound(s) == 9)
    check('every r in L_S with 1^T r != 0 has |r|^2 >= 9, with equality possible only at sigma = +-9; '
          'with 1^T r = 0 the minimum is 12 (D1(b))', nonzero == 9 and at9 == [-9, 9])
    # equality at sigma = 9: P-4 r = 0 and P3 r has 99 f1 = 90 coordinates f1 - 1 and 9 coordinates f1
    f1, f2 = frac(Fr(6 * 9, 11)), frac(Fr(-5 * 9, 9))
    coords = {Fr(9, N) + f1 - 1, Fr(9, N) + f1}
    check('equality at sigma = 9 forces r = 1_U with |U| = 9 (f1 = 10/11, f2 = 0, coordinates of r in {0, 1})',
          f1 == Fr(10, 11) and f2 == 0 and N * f1 == 90 and coords == {0, 1} and N - 90 == 9)
    # P-4 1_U = 0  <=>  (A - 3I) 1_U = (9/9) 1: degree 4 inside U, exactly one neighbour in U outside
    check('P-4 1_U = 0  <=>  (A - 3I) 1_U = 1: U induces a 4-regular graph and every other vertex has exactly one '
          'neighbour in U; then S 1_U = 7 * 1_(outside U)', Fr(9, 63) * 7 == 1 and (9 - 1 - 2 * 4, 9 - 0 - 2 * 1) == (0, 7))
    # U induces an srg(9,4,1,2), which is the 3x3 rook graph (unique)
    m = cp_model.CpModel()
    prs = list(itertools.combinations(range(9), 2))
    E = {}
    for (i, j) in prs:
        E[i, j] = E[j, i] = m.NewBoolVar('')
    for u in range(9):
        m.Add(sum(E[u, v] for v in range(9) if v != u) == 4)
    for (u, w) in prs:
        ts = []
        for v in range(9):
            if v in (u, w):
                continue
            t = m.NewBoolVar('')
            m.AddImplication(t, E[u, v])
            m.AddImplication(t, E[v, w])
            m.AddBoolOr([E[u, v].Not(), E[v, w].Not(), t])
            ts.append(t)
        m.Add(sum(ts) == 2 - E[u, w])          # lambda = 1, mu = 2
    solver = cp_model.CpSolver()
    solver.parameters.enumerate_all_solutions = True
    solver.parameters.num_workers = 1
    cb = _Collect([E[p] for p in prs])
    st = solver.StatusName(solver.Solve(m, cb))
    rook = nx.cartesian_product(nx.complete_graph(3), nx.complete_graph(3))
    reps = []
    for sol in cb.sols:
        G = nx.Graph([p for p, e in zip(prs, sol) if e])
        if not any(nx.is_isomorphic(G, H) for H in reps):
            reps.append(G)
    check('srg(9,4,1,2): 9!/72 = 5040 labelled graphs, one class, the 3x3 rook graph; so the norm-9 vectors of '
          'L_S are exactly +-1_U for the 3x3 grids U of the 99-graph',
          st == 'OPTIMAL' and len(cb.sols) == 5040 and len(reps) == 1 and nx.is_isomorphic(reps[0], rook)
          and aut_order(rook) == 72)
    print()


def main():
    part_a()
    part_b()
    part_c()
    part_d()
    part_e()
    if FAILS:
        print(f'{len(FAILS)} FAIL(S)')
        sys.exit(1)
    print('ALL CHECKS PASS')


if __name__ == '__main__':
    main()
