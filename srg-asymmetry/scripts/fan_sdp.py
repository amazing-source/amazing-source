"""Fan-rooted moment SDP for srg(2N^2+1, 2N, 1, 2).

Fix a vertex v.  Its N lines give 2N points (point p lies on line p // 2, its line-mate is p ^ 1), and every
vertex at distance 2 is the unique second common neighbour x(p,q) of two points on different lines.  So the
graph is the adjacency A on the K = 2N(N-1) labels ("cross pairs"), subject to
  (deg)  for a label e and a point r: #{f ~ e : r in f} = 1 if r or its mate lies in e, else 2;
  (lam/mu) for labels e != f: sum_g A_eg A_fg = 2 - |e n f| - A_ef.
Averaging over v and over the frame group W (2^N N!) gives W-invariant first moments m (orbits of label pairs)
and second moments y (orbits of pairs of label pairs).  Constraints:
  - (deg) on m;  (lam/mu) on (y, m);  (deg) multiplied by every A_gh (Sherali-Adams) on (y, m);
  - y(P,P) = m(P);  0 <= y <= m;  y >= m + m' - 1;
  - the moment matrix [[1, m^T], [m, M(y)]] is PSD (cutting planes).
The twist is n3 = (number of edges) * (N - 1) * (1 - m_flat), m_flat = P(x(p,q) ~ x(p,q')) for line-mates q, q'.
Usage: python3 fan_sdp.py N [rounds]
"""
import sys, itertools, time
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog
import igraph as ig


def setup(N):
    P = 2 * N
    labels = [(p, q) for p in range(P) for q in range(p + 1, P) if p // 2 != q // 2]
    lid = {e: i for i, e in enumerate(labels)}
    return P, labels, lid


def canon_config(N, groups):
    """groups: list of tuples of labels; each group gets its own colour (a label in several groups gets the
    colour of its membership set).  Returns a canonical key under the frame group W (and under permutations
    of groups with equal role, handled by the caller)."""
    P = 2 * N
    members = {}
    for gi, g in enumerate(groups):
        for e in g:
            members.setdefault(e, set()).add(gi)
    elist = sorted(members)
    nv = N + P + len(elist)
    edges = [(l, N + p) for p in range(P) for l in [p // 2]]
    colors = [0] * N + [1] * P
    for k, e in enumerate(elist):
        x = N + P + k
        edges += [(x, N + e[0]), (x, N + e[1])]
        colors.append(2 + sum(1 << gi for gi in members[e]))
    g = ig.Graph(n=nv, edges=edges)
    perm = g.canonical_permutation(color=colors, sh='fl')
    h = g.permute_vertices(perm)
    # igraph's permute_vertices(perm) makes new vertex i out of old vertex perm[i]; colours must follow the
    # same convention (the canonical_permutation docstring describes the opposite direction)
    newcol = [colors[perm[i]] for i in range(nv)]
    return (tuple(sorted(tuple(sorted(e)) for e in h.get_edgelist())), tuple(newcol))


def pair_key(N, a, b):
    return canon_config(N, [(a, b)])


def pairpair_key(N, P1, P2):
    k1 = canon_config(N, [P1, P2]); k2 = canon_config(N, [P2, P1])
    return min(k1, k2)


def _rows(args):
    N, labels, pairs, i0, i1 = args
    out = []
    for i in range(i0, i1):
        a, b = pairs[i]
        row = []
        for j in range(i, len(pairs)):
            c, d = pairs[j]
            row.append(pairpair_key(N, (labels[a], labels[b]), (labels[c], labels[d])))
        out.append(row)
    return i0, out


def build(N, verbose=True, cache=None, procs=4):
    import os, pickle
    from multiprocessing import Pool
    if cache and os.path.exists(cache):
        return pickle.load(open(cache, 'rb'))
    t0 = time.time()
    P, labels, lid = setup(N)
    K = len(labels)
    pairs = [(a, b) for a in range(K) for b in range(a + 1, K)]
    pid = {pr: i for i, pr in enumerate(pairs)}
    porb = {}; pair_orbit = np.zeros(len(pairs), dtype=np.int64)
    for i, (a, b) in enumerate(pairs):
        pair_orbit[i] = porb.setdefault(pair_key(N, labels[a], labels[b]), len(porb))
    npairs = len(pairs)
    if verbose:
        print(f'N = {N}: {K} labels, {npairs} label pairs, {len(porb)} first-moment orbits ({time.time() - t0:.0f}s)',
              flush=True)
    # balanced row chunks (row i has npairs - i entries)
    chunks = []; tot = npairs * (npairs + 1) // 2; per = tot // (procs * 8) + 1; i0 = 0; acc = 0
    for i in range(npairs):
        acc += npairs - i
        if acc >= per or i == npairs - 1:
            chunks.append((N, labels, pairs, i0, i + 1)); i0 = i + 1; acc = 0
    yorb = {}
    Morb = np.zeros((npairs, npairs), dtype=np.int32)
    with Pool(procs) as pool:
        for i0, rows in pool.imap_unordered(_rows, chunks):
            for di, row in enumerate(rows):
                i = i0 + di
                for dj, key in enumerate(row):
                    j = i + dj
                    o = yorb.setdefault(key, len(yorb))
                    Morb[i, j] = o; Morb[j, i] = o
    if verbose:
        print(f'  second-moment orbits: {len(yorb)} ({time.time() - t0:.0f}s)', flush=True)
    res = (P, labels, lid, pairs, pid, pair_orbit, len(porb), Morb, len(yorb))
    if cache:
        pickle.dump(res, open(cache, 'wb'))
    return res


def fan_system(N, cache=None, verbose=True):
    from scipy.sparse.linalg import eigsh
    P, labels, lid, pairs, pid, pair_orbit, nm, Morb, ny = build(N, verbose, cache)
    K = len(labels); npairs = len(pairs)
    nv = nm + ny                                   # variables: m[0..nm), y[nm..nm+ny)
    def pidx(a, b):
        return pid[(a, b) if a < b else (b, a)]
    def common(e, f):
        return len(set(labels[e]) & set(labels[f]))
    rows, cols, vals, rhs = [], [], [], []
    def add_eq(terms, b):
        r = len(rhs)
        for c, v in terms.items():
            if v:
                rows.append(r); cols.append(c); vals.append(v)
        rhs.append(b)
    e0 = 0                                         # W is transitive on labels
    def d(e, r):
        return 1 if (r in labels[e] or (r ^ 1) in labels[e]) else 2
    # (deg) on m
    for r in range(P):
        terms = {}
        for f in range(K):
            if f != e0 and r in labels[f]:
                o = int(pair_orbit[pidx(e0, f)]); terms[o] = terms.get(o, 0) + 1
        add_eq(terms, d(e0, r))
    # (lam/mu) for one representative pair per first-moment orbit
    reps = {}
    for i, (a, b) in enumerate(pairs):
        reps.setdefault(int(pair_orbit[i]), (a, b))
    for o, (e, f) in reps.items():
        terms = {o: 1}
        for g in range(K):
            if g in (e, f):
                continue
            O = nm + int(Morb[pidx(e, g), pidx(f, g)]); terms[O] = terms.get(O, 0) + 1
        add_eq(terms, 2 - common(e, f))
    # (diag) y(P,P) = m(P)
    for o, (e, f) in reps.items():
        i = pidx(e, f)
        add_eq({nm + int(Morb[i, i]): 1, o: -1}, 0)
    # (SA) (deg at e0, r) * A_Q for every pair Q
    for r in range(P):
        fs_ = [f for f in range(K) if f != e0 and r in labels[f]]
        for q in range(npairs):
            terms = {int(pair_orbit[q]): -d(e0, r)}
            for f in fs_:
                O = nm + int(Morb[pidx(e0, f), q]); terms[O] = terms.get(O, 0) + 1
            add_eq(terms, 0)
    Aeq = sp.csr_matrix((vals, (rows, cols)), shape=(len(rhs), nv)); beq = np.array(rhs, dtype=float)
    # bounds: y_O <= m(P), y_O <= m(Q), y_O >= m(P) + m(Q) - 1 for one representative (P, Q) per orbit
    orep = {}
    iu, ju = np.triu_indices(npairs)
    flat = Morb[iu, ju]
    first = {}
    for k_, o in enumerate(flat):
        if int(o) not in first:
            first[int(o)] = (int(iu[k_]), int(ju[k_]))
    ub_r, ub_c, ub_v, ub_b = [], [], [], []
    def add_ub(terms, b):
        r = len(ub_b)
        for c, v in terms.items():
            ub_r.append(r); ub_c.append(c); ub_v.append(v)
        ub_b.append(b)
    for o, (i, j) in first.items():
        mi, mj = int(pair_orbit[i]), int(pair_orbit[j])
        add_ub({nm + o: 1, mi: -1}, 0)
        if mj != mi:
            add_ub({nm + o: 1, mj: -1}, 0)
        tt = {mi: 1}; tt[mj] = tt.get(mj, 0) + 1; tt[nm + o] = -1
        add_ub(tt, 1)
    A0 = sp.csr_matrix((ub_v, (ub_r, ub_c)), shape=(len(ub_b), nv)); b0 = np.array(ub_b, dtype=float)
    if verbose:
        print(f'  LP: {nv} variables, {Aeq.shape[0]} equalities, {A0.shape[0]} inequalities', flush=True)
    # flat orbit: x(p,q) ~ x(p,q') with q' the line-mate of q
    a = lid[(0, 2)]; b = lid[(0, 3)]
    oflat = int(pair_orbit[pidx(a, b)])
    oC = int(pair_orbit[pidx(lid[(0, 2)], lid[(1, 3)])])
    # orbit sizes (unordered, at one vertex) and representatives, for linking with induced counts
    msize = np.bincount(pair_orbit, minlength=nm)
    ysize = np.bincount(flat, minlength=ny)
    return dict(nm=nm, ny=ny, nv=nv, Aeq=Aeq, beq=beq, A0=A0, b0=b0, Morb=Morb, pair_orbit=pair_orbit,
                npairs=npairs, oflat=oflat, oC=oC, labels=labels, pairs=pairs, mreps=reps, yreps=first,
                msize=msize, ysize=ysize)


def fan_cuts(S, x, max_clusters=25):
    """Cluster cuts for the fan moment matrix at the point x (fan variables only)."""
    nm, ny, nv, Morb, pair_orbit, npairs = S['nm'], S['ny'], S['nv'], S['Morb'], S['pair_orbit'], S['npairs']
    mvals = x[:nm]; yvals = x[nm:]
    Y = np.empty((npairs + 1, npairs + 1)); Y[0, 0] = 1
    mv = mvals[pair_orbit]; Y[0, 1:] = mv; Y[1:, 0] = mv; Y[1:, 1:] = yvals[Morb]
    w, U = np.linalg.eigh(Y)
    neg = [e for e in range(len(w)) if w[e] < -1e-9]
    clusters = []
    for e in neg:
        if clusters and abs(w[e] - w[clusters[-1][-1]]) < 1e-6 * max(1, abs(w[e])):
            clusters[-1].append(e)
        else:
            clusters.append([e])
    out = []
    for cl in (clusters[:max_clusters] + ([[neg[0]]] if neg else [])):
        Ucl = U[:, cl]
        u0sq = float((Ucl[0] ** 2).sum())
        coef = np.zeros(nv)
        np.add.at(coef, pair_orbit, 2 * (Ucl[0][None, :] * Ucl[1:]).sum(1))
        coef[nm:] += np.bincount(Morb.ravel(), weights=(Ucl[1:] @ Ucl[1:].T).ravel(), minlength=ny)
        nz = np.nonzero(np.abs(coef) > 1e-14)[0]
        if len(nz):
            sc = np.abs(coef[nz]).max()
            out.append((nz, -coef[nz] / sc, u0sq / sc))        # row . x <= rhs
    return out, (w.min() if len(w) else 0.0)


def solve(N, rounds=60, cache=None, verbose=True):
    from scipy.sparse.linalg import eigsh
    P, labels, lid, pairs, pid, pair_orbit, nm, Morb, ny = build(N, verbose, cache)
    K = len(labels); npairs = len(pairs)
    nv = nm + ny                                   # variables: m[0..nm), y[nm..nm+ny)
    def pidx(a, b):
        return pid[(a, b) if a < b else (b, a)]
    def common(e, f):
        return len(set(labels[e]) & set(labels[f]))
    rows, cols, vals, rhs = [], [], [], []
    def add_eq(terms, b):
        r = len(rhs)
        for c, v in terms.items():
            if v:
                rows.append(r); cols.append(c); vals.append(v)
        rhs.append(b)
    e0 = 0                                         # W is transitive on labels
    def d(e, r):
        return 1 if (r in labels[e] or (r ^ 1) in labels[e]) else 2
    # (deg) on m
    for r in range(P):
        terms = {}
        for f in range(K):
            if f != e0 and r in labels[f]:
                o = int(pair_orbit[pidx(e0, f)]); terms[o] = terms.get(o, 0) + 1
        add_eq(terms, d(e0, r))
    # (lam/mu) for one representative pair per first-moment orbit
    reps = {}
    for i, (a, b) in enumerate(pairs):
        reps.setdefault(int(pair_orbit[i]), (a, b))
    for o, (e, f) in reps.items():
        terms = {o: 1}
        for g in range(K):
            if g in (e, f):
                continue
            O = nm + int(Morb[pidx(e, g), pidx(f, g)]); terms[O] = terms.get(O, 0) + 1
        add_eq(terms, 2 - common(e, f))
    # (diag) y(P,P) = m(P)
    for o, (e, f) in reps.items():
        i = pidx(e, f)
        add_eq({nm + int(Morb[i, i]): 1, o: -1}, 0)
    # (SA) (deg at e0, r) * A_Q for every pair Q
    for r in range(P):
        fs_ = [f for f in range(K) if f != e0 and r in labels[f]]
        for q in range(npairs):
            terms = {int(pair_orbit[q]): -d(e0, r)}
            for f in fs_:
                O = nm + int(Morb[pidx(e0, f), q]); terms[O] = terms.get(O, 0) + 1
            add_eq(terms, 0)
    Aeq = sp.csr_matrix((vals, (rows, cols)), shape=(len(rhs), nv)); beq = np.array(rhs, dtype=float)
    # bounds: y_O <= m(P), y_O <= m(Q), y_O >= m(P) + m(Q) - 1 for one representative (P, Q) per orbit
    orep = {}
    iu, ju = np.triu_indices(npairs)
    flat = Morb[iu, ju]
    first = {}
    for k_, o in enumerate(flat):
        if int(o) not in first:
            first[int(o)] = (int(iu[k_]), int(ju[k_]))
    ub_r, ub_c, ub_v, ub_b = [], [], [], []
    def add_ub(terms, b):
        r = len(ub_b)
        for c, v in terms.items():
            ub_r.append(r); ub_c.append(c); ub_v.append(v)
        ub_b.append(b)
    for o, (i, j) in first.items():
        mi, mj = int(pair_orbit[i]), int(pair_orbit[j])
        add_ub({nm + o: 1, mi: -1}, 0)
        if mj != mi:
            add_ub({nm + o: 1, mj: -1}, 0)
        tt = {mi: 1}; tt[mj] = tt.get(mj, 0) + 1; tt[nm + o] = -1
        add_ub(tt, 1)
    A0 = sp.csr_matrix((ub_v, (ub_r, ub_c)), shape=(len(ub_b), nv)); b0 = np.array(ub_b, dtype=float)
    if verbose:
        print(f'  LP: {nv} variables, {Aeq.shape[0]} equalities, {A0.shape[0]} inequalities', flush=True)
    # flat orbit: x(p,q) ~ x(p,q') with q' the line-mate of q
    a = lid[(0, 2)]; b = lid[(0, 3)]
    oflat = int(pair_orbit[pidx(a, b)])
    edges_ = (2 * N * N + 1) * N                 # number of edges = n k / 2
    out = {}
    for sense in ('max', 'min'):
        c = np.zeros(nv); c[oflat] = 1.0 if sense == 'min' else -1.0
        cutsA, cutsb = [], []
        t0 = time.time()
        for rnd in range(rounds):
            A = sp.vstack([A0] + cutsA).tocsr() if cutsA else A0
            b = np.concatenate([b0, np.array(cutsb)]) if cutsb else b0
            r = linprog(c, A_ub=A, b_ub=b, A_eq=Aeq, b_eq=beq, bounds=[(0, 1)] * nv, method='highs')
            if r.status != 0:
                print(f'  {sense}: LP status {r.status}: {r.message} (round {rnd})', flush=True)
                out[sense] = ('LP status %d' % r.status, None); break
            x = r.x; mvals = x[:nm]; yvals = x[nm:]
            Mx = yvals[Morb]
            mv = mvals[pair_orbit]
            Y = np.empty((npairs + 1, npairs + 1)); Y[0, 0] = 1; Y[0, 1:] = mv; Y[1:, 0] = mv; Y[1:, 1:] = Mx
            w, U = np.linalg.eigh(Y)
            val = x[oflat]
            added = 0
            # group negative eigenvalues into clusters (W-symmetry makes them highly degenerate);
            # one cut per cluster: sum_{u in cluster} u^T Y u >= 0, plus the single most negative vector
            neg = [e for e in range(len(w)) if w[e] < -1e-9]
            clusters = []
            for e in neg:
                if clusters and abs(w[e] - w[clusters[-1][-1]]) < 1e-6 * max(1, abs(w[e])):
                    clusters[-1].append(e)
                else:
                    clusters.append([e])
            groups = [cl for cl in clusters[:25]] + [[neg[0]]] if neg else []
            for cl in groups:
                Ucl = U[:, cl]
                u0sq = float((Ucl[0] ** 2).sum())
                coef = np.zeros(nv)
                np.add.at(coef, pair_orbit, 2 * (Ucl[0][None, :] * Ucl[1:]).sum(1))
                W2 = Ucl[1:] @ Ucl[1:].T
                coef[nm:] += np.bincount(Morb.ravel(), weights=W2.ravel(), minlength=ny)
                nz = np.nonzero(np.abs(coef) > 1e-14)[0]
                if len(nz) == 0:
                    continue
                sc = np.abs(coef[nz]).max()
                cutsA.append(sp.csr_matrix((-coef[nz] / sc, (np.zeros(len(nz), int), nz)), shape=(1, nv)))
                cutsb.append(u0sq / sc); added += 1
            n3 = edges_ * (N - 1) * (1 - val)
            if verbose:
                print(f'  {sense} round {rnd}: m_flat = {val:.6f} (n3 = {n3:.2f}), min eigenvalue {w.min():.3e}, '
                      f'cuts {len(cutsb)} ({time.time() - t0:.0f}s)', flush=True)
            if added == 0:
                out[sense] = ('converged', val, n3); break
        else:
            out[sense] = ('rounds exhausted (outer bound)', val, n3)
    print(out, flush=True)
    return out


if __name__ == '__main__':
    N = int(sys.argv[1])
    solve(N, rounds=int(sys.argv[2]) if len(sys.argv) > 2 else 60,
          cache=sys.argv[3] if len(sys.argv) > 3 else None)
