"""Third rung of the multipoint spherical method (arXiv:2609.37901, 2610.20259) for srg(v,k,1,2): 4-vertex references.

Every 4-vertex reference type H, two outside vertices: 6-vertex configurations.  Levels <= 5 are fixed by the
parameters (kpoint3.py); level 6 is an affine space of dimension r (free counts).  For each H and degree l the
16 x 16 block of projected Gegenbauer kernel sums (profiles of an outside vertex relative to H) is affine in the
free counts, with exact rational coefficients; the entries are formed exactly and scaled before the solver sees them.
SDP: maximize t such that every block of degree >= 3 minus t I is PSD, blocks of degree <= 2 are PSD, and all
level-6 counts are >= 0.  t* < 0 (clearly, and stable under solver changes) would mean infeasible, i.e. no such
graph, pending an exact dual certificate; t* >= 0 means this rung does not rule it out.
Usage: python3 -I kpoint4.py v k max_degree theta,n [theta,n ...]
"""
import itertools
import sys
from fractions import Fraction as Fr

import cvxpy as cp
import numpy as np

sys.path.insert(0, '/home/user/amazing-source/srg-asymmetry/crosspoll')
from kpoint3 import allowed, canon, counts, extend  # noqa: E402
from kpoint_fixed import gegenbauer, inv  # noqa: E402


def build(v, k, theta, n, L, w=None, t=None, verbose=True):
    lam, mu = 1, 2
    known, reps, idx6, x0, basis = counts(v, k, lam, mu, top=6)
    r = len(basis)
    sc = Fr(1)
    for i in range(6):
        sc *= v - i
    Zs = sc / v ** 4  # natural scale of a 6-vertex count: the free count is z = Zs * w, w of order 1
    if verbose:
        print(f'srg({v},{k},1,2) theta={theta} n={n}: level-6 classes {len(idx6)}, free counts {r}', flush=True)
    alpha, beta = Fr(theta, k), Fr(-(1 + theta), v - k - 1)
    d = n - 4
    P = gegenbauer(d, max(L, 1))
    profiles = list(itertools.product((0, 1), repeat=4))
    if w is None and r:
        w = cp.Variable(r)
    if t is None:
        t = cp.Variable()
    X0 = np.array([float(x / Zs) for x in x0])
    Bm = np.array([[float(b[j]) for b in basis] for j in range(len(x0))]) if r else np.zeros((len(x0), 0))
    cons = [X0 + Bm @ w >= 0] if r else []
    nb = 0
    for c, H in [(c, A) for c, A in reps.items() if c[0] == 4]:
        G = [[Fr(1) if i == j else (alpha if H[i][j] else beta) for j in range(4)] for i in range(4)]
        try:
            Gi = inv(G)
        except StopIteration:
            print(f'   reference {c}: singular Gram, skipped')
            continue
        u = {p: [alpha if p[i] else beta for i in range(4)] for p in profiles}
        qf = lambda a, b: sum(a[i] * Gi[i][j] * b[j] for i in range(4) for j in range(4))
        sets = {p: {i for i in range(4) if p[i]} for p in profiles}
        live = [p for p in profiles if allowed(extend(H, sets[p]), lam, mu)
                and known.get(canon(extend(H, sets[p])), 0) > 0]
        nrm = {p: 1 - qf(u[p], u[p]) for p in live}
        neg = [p for p in live if nrm[p] < 0]
        if neg:
            print(f'   reference {c}: negative projected norm at profiles {neg}: CONTRADICTION', flush=True)
        Fidx = {}
        for p in live:
            for q in live:
                for e in (0, 1):
                    F = extend(extend(H, sets[p]), sets[q] | ({4} if e else set()))
                    Fidx[p, q, e] = idx6[canon(F)] if allowed(F, lam, mu) else None
        m = len(live)
        for l in range(0, L + 1):
            C0 = [[Fr(0)] * m for _ in range(m)]
            Cl = [[[Fr(0)] * m for _ in range(m)] for _ in range(r)]
            for a, p in enumerate(live):
                for b, q in enumerate(live):
                    if a == b:
                        C0[a][b] += known[canon(extend(H, sets[p]))] * (nrm[p] ** l if l else 1) / sc
                    for e in (0, 1):
                        j = Fidx[p, q, e]
                        if j is None:
                            continue
                        if l == 0:
                            K = Fr(1)
                        else:
                            ww = (alpha if e else beta) - qf(u[p], u[q])
                            N2 = nrm[p] * nrm[q]
                            K = sum(P[l][jj] * ww ** jj * N2 ** ((l - jj) // 2) for jj in range(l % 2, l + 1, 2))
                        C0[a][b] += K * x0[j] / sc
                        for i in range(r):
                            if basis[i][j]:
                                Cl[i][a][b] += K * basis[i][j] * Zs / sc
            s = max([abs(x) for row in C0 for x in row] + [abs(x) for Ci in Cl for row in Ci for x in row])
            if s == 0:
                continue
            M = np.array([[float(x / s) for x in row] for row in C0])
            expr = M + (sum(np.array([[float(x / s) for x in row] for row in Cl[i]]) * w[i] for i in range(r)) if r else 0)
            expr = (expr + expr.T) / 2
            cons.append(expr - (t if l >= 3 else -1e-9) * np.eye(m) >> 0)
            nb += 1
    free = [j for j in range(len(x0)) if r and basis[0][j] == 1 and x0[j] == 0]
    return cons, w, t, nb, Zs, idx6, free


def run(v, k, eigs, L):
    """All eigenspaces in one program (the same counts must satisfy all of them); margin, then range of the free count."""
    cons, w, t, nbt = [], None, cp.Variable(), 0
    for theta, n in eigs:
        c, w, t, nb, sc, idx6, free = build(v, k, theta, n, L, w, t)
        cons += c
        nbt += nb
    prob = cp.Problem(cp.Maximize(t), cons + [t <= 1])
    prob.solve(solver='SCS')
    print(f'srg({v},{k},1,2) eigenspaces {eigs}: {nbt} blocks, max margin t* = {prob.value:.3e} ({prob.status})', flush=True)
    if w is not None:
        inv_idx = {i: c for c, i in idx6.items()}
        rng = []
        for sense in (cp.Minimize, cp.Maximize):
            pr = cp.Problem(sense(w[0]), cons + [t >= -1e-9])
            pr.solve(solver='SCS')
            rng.append(float(w[0].value) * float(sc) if w[0].value is not None else None)
        print(f'   free count: class {[inv_idx[j] for j in free]} (injective embeddings); feasible range '
              f'{rng[0]:.6g} .. {rng[1]:.6g}', flush=True)
    return prob.value


if __name__ == '__main__':
    v, k, L = map(int, sys.argv[1:4])
    eigs = [tuple(map(int, a.split(','))) for a in sys.argv[4:]]
    run(v, k, eigs, L)
