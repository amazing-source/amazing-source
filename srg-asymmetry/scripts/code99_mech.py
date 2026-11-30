"""Shared definitions for CODE99.md sections 8-9 (transport, star relations, mu-skeleton).

Fix a vertex v of a putative srg(99,14,1,2).  Its neighbours are the points (i, a): line i = 0..6 through v,
point a = 0, 1 on it.  A vertex at distance 2 is labelled by its two neighbours in N(v) (points on distinct
lines).  We study the star of x = (0, 0): the twelve distance-2 vertices s = (x; P) with P = (j, b), j >= 1.
The star matching M (the lines through x other than vx) is encoded by its transport type, a partition of 6.
"""
import itertools
import numpy as np

p = 7
PTS = [(i, a) for i in range(7) for a in range(2)]
X, XBAR = (0, 0), (0, 1)
STAR = [(j, b) for j in range(1, 7) for b in range(2)]
SID = {s: t for t, s in enumerate(STAR)}


def eps(a):
    return 1 if a == 0 else -1


def pval(l1, l2):
    """w0.w0' for distance-2 vertices with labels l1, l2 (Theorem 4.2): 4 + 4*(shared lines) + 2*sum eps*eps'."""
    d1 = {q[0]: q for q in l1}
    d2 = {q[0]: q for q in l2}
    sh = set(d1) & set(d2)
    return (4 + 4 * len(sh) + 2 * sum(eps(d1[l][1]) * eps(d2[l][1]) for l in sh)) % p


def nullspace_mod(mat):
    """Basis (rows) of the right kernel of mat over GF(p)."""
    M = [list(map(int, r)) for r in (np.array(mat, dtype=np.int64) % p)]
    rows, cols = len(M), len(M[0])
    piv, r = [], 0
    for c in range(cols):
        pv = next((i for i in range(r, rows) if M[i][c]), None)
        if pv is None:
            continue
        M[r], M[pv] = M[pv], M[r]
        iv = pow(M[r][c], -1, p)
        M[r] = [(v * iv) % p for v in M[r]]
        for i in range(rows):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [(a - f * b) % p for a, b in zip(M[i], M[r])]
        piv.append(c)
        r += 1
        if r == rows:
            break
    out = []
    for fc in [c for c in range(cols) if c not in piv]:
        y = [0] * cols
        y[fc] = 1
        for i, c in enumerate(piv):
            y[c] = (-M[i][fc]) % p
        out.append(y)
    return np.array(out, dtype=np.int64).reshape(-1, cols)


def rank_mod(mat):
    mat = np.array(mat, dtype=np.int64)
    if mat.size == 0:
        return 0
    return mat.shape[1] - len(nullspace_mod(mat))


def partitions(n, mx=None):
    mx = n if mx is None else mx
    if n == 0:
        yield ()
        return
    for k in range(min(n, mx), 0, -1):
        for r in partitions(n - k, k):
            yield (k,) + r


def star_matching(part):
    """A representative star matching of the given transport type.  A cycle on lines j1..jk joins (j_t, 1) to
    (j_{t+1}, 0); a part 1 is the 'Hamming' edge (j,0)-(j,1)."""
    lines = list(range(1, 7))
    M, pos = [], 0
    for k in part:
        cyc = lines[pos:pos + k]
        pos += k
        if k == 1:
            M.append(((cyc[0], 1), (cyc[0], 0)))
        else:
            for t in range(k):
                M.append(((cyc[t], 1), (cyc[(t + 1) % k], 0)))
    return M


def transport_type(M):
    """Cycle partition (counted in lines through v) of B u M, B = pairs (j,0)-(j,1)."""
    adj = {s: [] for s in STAR}
    for j in range(1, 7):
        adj[(j, 0)].append((j, 1))
        adj[(j, 1)].append((j, 0))
    for a, b in M:
        adj[a].append(b)
        adj[b].append(a)
    seen, parts = set(), []
    for s0 in STAR:
        if s0 in seen:
            continue
        comp, st = set(), [s0]
        while st:
            s = st.pop()
            if s in comp:
                continue
            comp.add(s)
            st += adj[s]
        seen |= comp
        parts.append(len(comp) // 2)
    return tuple(sorted(parts, reverse=True))


def even_cycles(part):
    return sum(1 for k in part if k % 2 == 0)


def star_gram(M):
    """Residual Gram of the star: z_s.z_t = S_st - P(s,t) = 5J - 2(B + M) mod 7."""
    Mset = {frozenset(e) for e in M}
    G = np.zeros((12, 12), dtype=np.int64)
    for i, s in enumerate(STAR):
        for j, t in enumerate(STAR):
            if i == j:
                G[i, j] = 5
            else:
                S = 6 if frozenset((s, t)) in Mset else 1
                G[i, j] = (S - pval({X, s}, {X, t})) % p
    return G


def sum_zero_kernel(M):
    """Basis of {gamma : G gamma = 0, sum gamma = 0} (rows)."""
    G = star_gram(M)
    K = nullspace_mod(np.vstack([G, np.ones((1, 12), dtype=np.int64)]))
    return K


def skeleton(M):
    """mu-skeleton data: matched pairs (as index frozensets), the 60 non-matched pairs (index tuples) and the
    60 outside labels {P, Q} with P, Q off the line vx."""
    matched = {frozenset((SID[a], SID[b])) for a, b in M}
    nonm = [(a, b) for a, b in itertools.combinations(range(12), 2) if frozenset((a, b)) not in matched]
    labs = [(P, Q) for P, Q in itertools.combinations(STAR, 2) if P[0] != Q[0]]
    assert len(nonm) == 60 and len(labs) == 60
    return matched, nonm, labs


def h_values(gamma):
    """h(P) = 3 gamma_(x;P) + gamma_(x;P'), P' the other point of P's line (Section 8.4)."""
    return {P: (3 * int(gamma[SID[P]]) + int(gamma[SID[(P[0], 1 - P[1])]])) % p for P in STAR}


def add_skeleton(model, f, gg, matched, nonm, labs):
    """Constraints (a)-(e) of Section 8.3 on assignment variables
    f[u, k]  : outside vertex with label labs[u] is adjacent exactly to the non-matched pair nonm[k];
    gg[l, t] : the vertex (xbar; STAR[l]) is adjacent to star vertex t.
    Returns False if some constraint is trivially violated."""
    for u in range(60):
        vs = [f[u, k] for k in range(60) if (u, k) in f]
        if not vs:
            return False
        model.AddExactlyOne(vs)
    for k in range(60):
        vs = [f[u, k] for u in range(60) if (u, k) in f]
        if not vs:
            return False
        model.AddExactlyOne(vs)
    for l in range(12):
        vs = [gg[l, t] for t in range(12) if (l, t) in gg]
        if not vs:
            return False
        model.AddExactlyOne(vs)
    for t in range(12):
        vs = [gg[l, t] for l in range(12) if (l, t) in gg]
        if not vs:
            return False
        model.AddExactlyOne(vs)
    for y in STAR:
        ybar = (y[0], 1 - y[1])
        wxy = SID[y]
        for t, st in enumerate(STAR):
            terms = [f[u, k] for u, (P, Q) in enumerate(labs) if y in (P, Q)
                     for k, pr in enumerate(nonm) if t in pr and (u, k) in f]
            if (wxy, t) in gg:
                terms.append(gg[wxy, t])
            if st == y:
                target = 1                                        # (d) partner condition
            else:                                                 # (e) star-to-star count
                target = 2 - (1 if st == ybar else 0) - (1 if frozenset((t, wxy)) in matched else 0)
            if not terms:
                if target:
                    return False
                continue
            model.Add(sum(terms) == target)
    return True
