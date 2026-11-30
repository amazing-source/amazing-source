"""CODE99.md Section 8: exact linear relations among the residuals of a star, for each transport type.

For each of the 11 transport types:
  * star rank (Lemma 8.2: 11 - 2e) and the Gram rank of N[v] u N[x] (= 14 + star rank);
  * sanity: the mu-skeleton model (Section 8.3) is satisfiable without a relation (CP-SAT, time limit);
  * every projective sum-zero kernel vector gamma passing the multiset test is tested with CP-SAT (Theorem 8.3);
  * for type (2,2,2): the largest q such that a q-dimensional relation space has one common skeleton
    (Lambda = annihilator of the relation space, enumerated through the xbar-bijection with rank pruning).
Prints the bound m >= 11 + 2e - 2q of Theorem 8.4.
Usage: python3 code99_star_relations.py [--quick] [--q2]
  --quick skips the long (2,2,2) individual test; --q2 also tests 2-dimensional relation spaces for (2,2,2) (slow).
"""
import itertools, sys, time
from collections import Counter
import numpy as np
import networkx as nx
from ortools.sat.python import cp_model
from code99_mech import (p, PTS, X, XBAR, STAR, SID, partitions, star_matching, transport_type, even_cycles,
                         star_gram, sum_zero_kernel, skeleton, h_values, add_skeleton, nullspace_mod, rank_mod)


def gram_rank_U(M):
    U = ['v'] + PTS + [('w', s) for s in STAR]
    ix = {u: k for k, u in enumerate(U)}
    n = len(U)
    A = np.zeros((n, n), dtype=np.int64)
    def ed(a, b): A[ix[a], ix[b]] = A[ix[b], ix[a]] = 1
    for q in PTS: ed('v', q)
    for i in range(7): ed((i, 0), (i, 1))
    for s in STAR: ed(('w', s), X); ed(('w', s), s)
    for s, t in M: ed(('w', s), ('w', t))
    S = (np.ones((n, n), dtype=np.int64) - np.eye(n, dtype=np.int64) - 2 * A) % p
    return rank_mod(S)


def solve(model, timeout):
    sol = cp_model.CpSolver()
    sol.parameters.max_time_in_seconds = timeout
    sol.parameters.num_workers = 4
    r = sol.Solve(model)
    return {cp_model.OPTIMAL: True, cp_model.FEASIBLE: True, cp_model.INFEASIBLE: False}.get(r, None)


def relation_feasible(gamma, M, timeout=30.0):
    """One relation gamma (sum 0, in the star kernel): is there a skeleton with gamma(N_u) = -h(P)-h(Q)?"""
    matched, nonm, labs = skeleton(M)
    h = h_values(gamma)
    m = cp_model.CpModel()
    f = {(u, k): m.NewBoolVar('') for u, (P, Q) in enumerate(labs) for k, (a, b) in enumerate(nonm)
         if (gamma[a] + gamma[b]) % p == (-h[P] - h[Q]) % p}
    gg = {(l, t): m.NewBoolVar('') for l, P in enumerate(STAR) for t in range(12) if gamma[t] % p == (-h[P]) % p}
    if not add_skeleton(m, f, gg, matched, nonm, labs):
        return False
    return solve(m, timeout)


def multiset_ok(gamma, M):
    matched, nonm, labs = skeleton(M)
    h = h_values(gamma)
    if Counter(int(-h[s] % p) for s in STAR) != Counter(int(v) for v in gamma):
        return False
    return (Counter(int((-h[P] - h[Q]) % p) for P, Q in labs) ==
            Counter(int((gamma[a] + gamma[b]) % p) for a, b in nonm))


def skeleton_sat_without_relation(M, timeout=60.0):
    matched, nonm, labs = skeleton(M)
    m = cp_model.CpModel()
    f = {(u, k): m.NewBoolVar('') for u in range(60) for k in range(60)}
    gg = {(l, t): m.NewBoolVar('') for l in range(12) for t in range(12)}
    if not add_skeleton(m, f, gg, matched, nonm, labs):
        return False
    return solve(m, timeout)


def max_relation_dim_at_least(M, q0, timeout=60.0):
    """Is there a relation space of dimension >= q0 with one common skeleton?  Returns (#Lambda, #feasible)."""
    K0 = sum_zero_kernel(M)
    d = len(K0)
    c = d - q0
    if c < 0:
        return 0, 0
    e = {s: K0[:, SID[s]] % p for s in STAR}
    hP = {P: (3 * e[P] + e[(P[0], 1 - P[1])]) % p for P in STAR}
    matched, nonm, labs = skeleton(M)
    Gf = {(P, t): (hP[P] + e[STAR[t]]) % p for P in STAR for t in range(12)}
    Ff = {(u, k): (hP[labs[u][0]] + hP[labs[u][1]] + e[STAR[nonm[k][0]]] + e[STAR[nonm[k][1]]]) % p
          for u in range(60) for k in range(60)}
    def reduce_basis(B):
        out = []
        for b in B:
            if rank_mod(out + [list(map(int, b))]) > len(out):
                out.append(list(map(int, b)))
        return out
    spans = {}
    def rec(k, used, basis):
        if k == 12:
            key = tuple(sorted(tuple(r) for r in nullspace_mod(np.array(basis)).tolist())) if basis else ('all',)
            spans[key] = basis
            return
        for t in range(12):
            if t in used:
                continue
            nb = reduce_basis(basis + [Gf[(STAR[k], t)]])
            if len(nb) <= c:
                rec(k + 1, used | {t}, nb)
    rec(0, frozenset(), [])
    feasible = 0
    for basis in spans.values():
        cands = [basis]
        if len(basis) < c:   # extend by further functionals (Lambda is spanned by the 72 assigned ones)
            pool = list({tuple(int(x) for x in v) for v in list(Ff.values()) + list(Gf.values())})
            cands = [nb for extra in itertools.combinations(pool, c - len(basis))
                     for nb in [reduce_basis(basis + [list(x) for x in extra])] if len(nb) == c]
        for B in cands:
            rB = rank_mod(B)
            inL = lambda v: rank_mod(B + [list(map(int, v))]) == rB
            okx = [(SID[P], t) for P in STAR for t in range(12) if inL(Gf[(P, t)])]
            okf = [(u, k) for u in range(60) for k in range(60) if inL(Ff[(u, k)])]
            Gx = nx.Graph(); Gx.add_edges_from((('P', l), ('t', t)) for l, t in okx)
            Gp = nx.Graph(); Gp.add_edges_from((('u', u), ('k', k)) for u, k in okf)
            if len(nx.bipartite.maximum_matching(Gx, top_nodes=[n for n in Gx if n[0] == 'P'])) // 2 < 12:
                continue
            if len(nx.bipartite.maximum_matching(Gp, top_nodes=[n for n in Gp if n[0] == 'u'])) // 2 < 60:
                continue
            m = cp_model.CpModel()
            f = {(u, k): m.NewBoolVar('') for u, k in okf}
            gg = {(l, t): m.NewBoolVar('') for l, t in okx}
            if add_skeleton(m, f, gg, matched, nonm, labs) and solve(m, timeout) is not False:
                feasible += 1
    return len(spans), feasible


if __name__ == '__main__':
    quick = '--quick' in sys.argv
    print('type | e | star rank | Gram rank N[v]uN[x] | skeleton sat (no relation) | relations: tested/feasible')
    qmax = {}
    for part in partitions(6):
        M = star_matching(part)
        assert transport_type(M) == part
        e = even_cycles(part)
        rk = rank_mod(star_gram(M))
        assert rk == 11 - 2 * e
        K0 = sum_zero_kernel(M)
        sk = skeleton_sat_without_relation(M)
        tested = feas = 0
        t0 = time.time()
        if len(K0) and not (quick and part == (2, 2, 2)):
            for coef in itertools.product(range(p), repeat=len(K0)):
                if not any(coef) or next(c for c in coef if c) != 1:
                    continue
                g = (np.array(coef) @ K0) % p
                if not multiset_ok(g, M):
                    continue
                tested += 1
                feas += relation_feasible(g, M) is not False
        qmax[part] = 0 if feas == 0 else None
        print(f'{part} | {e} | {rk} | {gram_rank_U(M)} | {sk} | {tested}/{feas}  ({time.time()-t0:.0f}s)', flush=True)
    M = star_matching((2, 2, 2))
    for q0 in ((4, 3, 2) if '--q2' in sys.argv else (4, 3)):
        t0 = time.time()
        nL, nf = max_relation_dim_at_least(M, q0)
        print(f'(2,2,2): relation spaces of dimension >= {q0}: candidate Lambdas {nL}, feasible {nf} ({time.time()-t0:.0f}s)',
              flush=True)
        if nf == 0:
            qmax[(2, 2, 2)] = q0 - 1
        else:
            break
    print('\nTheorem 7.4 bounds  m >= 11 + 2e - 2q:')
    for part in partitions(6):
        e = even_cycles(part)
        q = qmax.get(part)
        print(f'  {part}: e = {e}, q <= {q}, m >= {11 + 2 * e - 2 * q if q is not None else "?"}')
