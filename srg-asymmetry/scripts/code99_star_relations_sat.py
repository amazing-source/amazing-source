"""CODE99.md Section 8, independent check of Theorem 8.3 (no shared code with code99_mech.py).
Independent re-derivation and SAT check (pysat/CaDiCaL) of the exact-relation test for a star X_x.
Setup from scratch: v; lines 0..6 with points (i,0),(i,1); x = (0,0), xbar = (0,1).  Star X_x: vertices s=(j,b), j=1..6
(label {x,(j,b)}).  Matching M of the star from the transport type.  Kernel: gamma with G gamma = 0, sum gamma = 0,
G = Gram of star residuals with entries z_w.z_w' = S_ww' - P(w,w'),  P = 4 + 4*(shared lines) + 2*sum eps eps'.
Relation word c on N[v] u X_x: c is recomputed by solving the inside-U equations directly (no closed form):
  for u in U: c_u + 2 (A_U c)_u = sigma,  with c restricted to X_x equal to gamma.
Outside conditions: u with label {P,Q} (off line 0): c_P + c_Q + gamma(N_u) = 4 sigma ;  u=(xbar,P): c_xbar + c_P + gamma_psi = 4 sigma."""
import itertools, sys, numpy as np
from pysat.solvers import Solver
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
p = 7
pts = [(i, a) for i in range(7) for a in range(2)]
star = [(j, b) for j in range(1, 7) for b in range(2)]
def eps(a): return 1 if a == 0 else -1
def Pval(w1, w2):   # w = frozenset of two points (labels); projection product
    L1 = {q[0]: q for q in w1}; L2 = {q[0]: q for q in w2}
    sh = set(L1) & set(L2)
    return (4 + 4 * len(sh) + 2 * sum(eps(L1[l][1]) * eps(L2[l][1]) for l in sh)) % p
def solve_mod(Aeq, beq):
    """all solutions of Aeq y = beq mod p: particular + nullspace basis"""
    M = [list(map(int, r)) + [int(b)] for r, b in zip(np.array(Aeq) % p, np.array(beq) % p)]
    rows, cols = len(M), len(M[0]) - 1; piv = []; r = 0
    for c in range(cols):
        pv = next((i for i in range(r, rows) if M[i][c]), None)
        if pv is None: continue
        M[r], M[pv] = M[pv], M[r]; iv = pow(M[r][c], -1, p); M[r] = [(v * iv) % p for v in M[r]]
        for i in range(rows):
            if i != r and M[i][c]:
                f = M[i][c]; M[i] = [(a - f * b) % p for a, b in zip(M[i], M[r])]
        piv.append(c); r += 1
    if any(all(v == 0 for v in M[i][:cols]) and M[i][cols] for i in range(rows)): return None, None
    y0 = [0] * cols
    for i, c in enumerate(piv): y0[c] = M[i][cols]
    basis = []
    for fc in [c for c in range(cols) if c not in piv]:
        y = [0] * cols; y[fc] = 1
        for i, c in enumerate(piv): y[c] = (-M[i][fc]) % p
        basis.append(y)
    return np.array(y0), np.array(basis, dtype=np.int64).reshape(-1, cols)
def matching(part):
    lines = list(range(1, 7)); M = []; pos = 0
    for k in part:
        cyc = lines[pos:pos + k]; pos += k
        if k == 1: M.append(((cyc[0], 1), (cyc[0], 0)))
        else:
            for t in range(k): M.append(((cyc[t], 1), (cyc[(t + 1) % k], 0)))
    return M
def check(part, verbose=True):
    M = matching(part); Mset = {frozenset(e) for e in M}
    lab = {s: frozenset({(0, 0), s}) for s in star}
    # star Gram
    G = np.zeros((12, 12), dtype=np.int64)
    for i, s in enumerate(star):
        for j, t in enumerate(star):
            if i == j: G[i, j] = 5
            else:
                S = 6 if frozenset((s, t)) in Mset else 1
                G[i, j] = (S - Pval(lab[s], lab[t])) % p
    _, K = solve_mod(np.vstack([G, np.ones((1, 12), dtype=np.int64)]), np.zeros(13, dtype=np.int64))
    if K is None or len(K) == 0:
        if verbose: print(f'type {part}: sum-zero kernel trivial'); return 0, 0
    # U and its adjacency
    U = ['v'] + pts + [('w', s) for s in star]; ix = {u: k for k, u in enumerate(U)}; n = len(U)
    AU = np.zeros((n, n), dtype=np.int64)
    def ed(a, b): AU[ix[a], ix[b]] = AU[ix[b], ix[a]] = 1
    for q in pts: ed('v', q)
    for i in range(7): ed((i, 0), (i, 1))
    for s in star: ed(('w', s), (0, 0)); ed(('w', s), s)
    for s, t in M: ed(('w', s), ('w', t))
    feasible = 0; tested = 0
    for coef in itertools.product(range(p), repeat=len(K)):
        if not any(coef) or next(c for c in coef if c) != 1: continue
        gam = (np.array(coef) @ K) % p
        # unknowns: c on N[v] (15), sigma determined; equations inside U
        # c_u + 2 (A c)_u - sum(c) = 0 for all u in U, with c_w fixed = gam on star
        nv = 15
        Aeq = []; beq = []
        for u in range(n):
            row = np.zeros(nv, dtype=np.int64); rhs = 0
            for t in range(n):
                coeff = ((1 if t == u else 0) + 2 * AU[u, t] - 1) % p
                if t < nv: row[t] = (row[t] + coeff) % p
                else: rhs = (rhs - coeff * gam[t - nv]) % p
            Aeq.append(row); beq.append(rhs)
        y0, Ny = solve_mod(Aeq, beq)
        if y0 is None: continue
        # the solution may not be unique (closed-neighbourhood word of v); any choice works (adds a word in C-perp)
        c = np.concatenate([y0, gam]) % p; sigma = int(c.sum()) % p
        cP = {q: int(c[ix[q]]) for q in pts}
        tested += 1
        # SAT model
        pool = IDPool(); cls = []
        twolab = [(P, Q) for P, Q in itertools.combinations(star, 2) if P[0] != Q[0]]
        nonm = [(a, b) for a, b in itertools.combinations(range(12), 2) if frozenset((star[a], star[b])) not in Mset]
        f = {}
        for u, (P, Q) in enumerate(twolab):
            need = (4 * sigma - cP[P] - cP[Q]) % p
            for k, (a, b) in enumerate(nonm):
                if (gam[a] + gam[b]) % p == need: f[u, k] = pool.id(('f', u, k))
        gg = {}
        for l, P in enumerate(star):
            need = (4 * sigma - cP[(0, 1)] - cP[P]) % p
            for t in range(12):
                if gam[t] % p == need: gg[l, t] = pool.id(('g', l, t))
        def eq(lits, k):
            if len(lits) < k or (not lits and k):
                cls.append([]); return
            if not lits: return
            cls.extend(CardEnc.equals(lits=lits, bound=k, vpool=pool, encoding=EncType.seqcounter).clauses)
        for u in range(60): eq([f[u, k] for k in range(60) if (u, k) in f], 1)
        for k in range(60): eq([f[u, k] for u in range(60) if (u, k) in f], 1)
        for l in range(12): eq([gg[l, t] for t in range(12) if (l, t) in gg], 1)
        for t in range(12): eq([gg[l, t] for l in range(12) if (l, t) in gg], 1)
        for y in star:
            ybar = (y[0], 1 - y[1]); wy = star.index(y)
            for t, st in enumerate(star):
                lits = [f[u, k] for u, (P, Q) in enumerate(twolab) if y in (P, Q) for k, pr in enumerate(nonm) if t in pr and (u, k) in f]
                if (wy, t) in gg: lits.append(gg[wy, t])
                if st == y: target = 1                                  # partner condition
                else: target = 2 - (st == ybar) - (frozenset((st, y)) in Mset)
                eq(lits, target)
        with Solver(name='cadical195', bootstrap_with=cls) as S:
            if S.solve(): feasible += 1
    if verbose: print(f'type {part}: projective sum-zero relations tested {tested}, locally feasible {feasible}')
    return tested, feasible
if __name__ == '__main__':
    parts = [(6,), (4, 2), (4, 1, 1), (3, 2, 1), (2, 2, 1, 1), (2, 1, 1, 1, 1)]
    if '--all' in sys.argv:
        parts.append((2, 2, 2))      # 19608 projective points; slow
    for part in parts:
        check(part)
