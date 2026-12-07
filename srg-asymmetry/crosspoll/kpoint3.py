"""Second rung of the multipoint spherical method (arXiv:2609.37901, 2610.20259) for srg(v,k,1,2).

Reference sets of 3 vertices. Two outside vertices x, y give 5-vertex configurations. Their counts are not fixed by
the parameters; they are unknowns tied together by the srg extension equations. inj(F) is the number of injective
induced embeddings of a labelled graph F; it is the same for isomorphic graphs.

Level h -> h+1, for each labelled h-vertex graph H and each set T of at most 2 of its vertices: the sum of
inj(H + new vertex adjacent to at least T) equals inj(H) times the number of outside vertices adjacent to all of T.
That number is v - h, k - deg, or lambda/mu minus the common neighbours inside H.

Levels 3 and 4 come out fixed (lambda = 1 forbids K4). Level 5 is an affine space. For each 3-vertex reference type
and each degree l, the 8 x 8 matrix (indexed by the adjacency profile of an outside vertex) of projected Gegenbauer
kernel sums is linear in the level-5 counts and must be PSD.  For lambda = 1, mu = 2 the extension equations turn
out to fix every level-5 count, so each block is an exact rational matrix and PSD is decided exactly (principal
minors).  Free counts, and with them a real SDP, start with 4-vertex references (6-point configurations).
Usage: python3 -I kpoint3.py [max_degree]
"""
import itertools
import math
import sys
from fractions import Fraction as Fr

sys.path.insert(0, '/home/user/amazing-source/srg-asymmetry/crosspoll')
from kpoint_fixed import gegenbauer, inv, psd  # noqa: E402

_canon = {}


def canon(A):
    key = tuple(map(tuple, A))
    if key not in _canon:
        n = len(A)
        best = min(tuple(A[p[i]][p[j]] for i in range(n) for j in range(i + 1, n))
                   for p in itertools.permutations(range(n)))
        _canon[key] = (n, best)
    return _canon[key]


def allowed(A, lam, mu):
    n = len(A)
    for a in range(n):
        for b in range(a + 1, n):
            c = sum(A[a][w] and A[b][w] for w in range(n))
            if c > (lam if A[a][b] else mu):
                return False
    return True


def extend(A, P):
    n = len(A)
    B = [row[:] + [int(i in P)] for i, row in enumerate(A)]
    B.append([int(i in P) for i in range(n)] + [0])
    return B


def rref_solve(rows, rhs, nvar):
    """Exact affine solution set of rows . x = rhs: (particular x0, null-space basis)."""
    M = [list(r) + [b] for r, b in zip(rows, rhs)]
    piv, r = [], 0
    for c in range(nvar):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        pv = M[r][c]
        M[r] = [x / pv for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        piv.append(c)
        r += 1
    for i in range(r, len(M)):
        if M[i][-1] != 0:
            raise ValueError('inconsistent extension equations')
    free = [c for c in range(nvar) if c not in piv]
    x0 = [Fr(0)] * nvar
    for i, c in enumerate(piv):
        x0[c] = M[i][-1]
    basis = []
    for f in free:
        b = [Fr(0)] * nvar
        b[f] = Fr(1)
        for i, c in enumerate(piv):
            b[c] = -M[i][f]
        basis.append(b)
    return x0, basis


def counts(v, k, lam, mu, top=5):
    """inj for every allowed class up to `top` vertices: levels <= 4 exact; level 5 as (x0, basis)."""
    known = {canon([[0]]): Fr(v)}
    reps = {canon([[0]]): [[0]]}
    for h in range(1, top):
        classes, rows, rhs = {}, [], []
        level = [(c, reps[c]) for c in known if c[0] == h]
        for c, A in level:
            for P in itertools.chain.from_iterable(itertools.combinations(range(h), s) for s in range(h + 1)):
                B = extend(A, set(P))
                if allowed(B, lam, mu):
                    cb = canon(B)
                    classes.setdefault(cb, B)
        idx = {c: i for i, c in enumerate(classes)}
        for c, A in level:
            deg = [sum(r) for r in A]
            for T in itertools.chain([()], itertools.combinations(range(h), 1), itertools.combinations(range(h), 2)):
                if len(T) == 0:
                    need = v - h
                elif len(T) == 1:
                    need = k - deg[T[0]]
                else:
                    a, b = T
                    need = (lam if A[a][b] else mu) - sum(A[a][w] and A[b][w] for w in range(h))
                row = [Fr(0)] * len(idx)
                for P in itertools.chain.from_iterable(itertools.combinations(range(h), s) for s in range(h + 1)):
                    if set(T) <= set(P):
                        B = extend(A, set(P))
                        if allowed(B, lam, mu):
                            row[idx[canon(B)]] += 1
                rows.append(row)
                rhs.append(known[c] * need)
        x0, basis = rref_solve(rows, rhs, len(idx))
        if h + 1 < top:
            if basis:
                raise ValueError(f'level {h + 1} not fixed by the parameters')
            for c, i in idx.items():
                known[c] = x0[i]
                reps[c] = classes[c]
        else:
            return known, reps, idx, x0, basis


def run(v, k, theta, n, L, verbose=True):
    """Exact check: for lambda = 1, mu = 2 every level-5 count is fixed (no free counts), so each block is an exact
    rational matrix; PSD is decided by its principal minors.  Returns the list of failing (reference, degree)."""
    lam, mu = 1, 2
    known, reps, idx5, x0, basis = counts(v, k, lam, mu)
    if basis:
        raise ValueError(f'{len(basis)} free level-5 counts: needs the SDP version')
    alpha, beta = Fr(theta, k), Fr(-(1 + theta), v - k - 1)
    d = n - 3
    P = gegenbauer(d, max(L, 1)) if d >= 2 else None
    profiles = list(itertools.product((0, 1), repeat=3))
    fails, nblocks = [], 0
    for c, H in [(c, A) for c, A in reps.items() if c[0] == 3]:
        G = [[Fr(1) if i == j else (alpha if H[i][j] else beta) for j in range(3)] for i in range(3)]
        try:
            Gi = inv(G)
        except StopIteration:
            if verbose:
                print(f'   reference {c}: singular Gram (the 3 vectors are dependent), skipped')
            continue
        u = {p: [alpha if p[i] else beta for i in range(3)] for p in profiles}
        qf = lambda a, b: sum(a[i] * Gi[i][j] * b[j] for i in range(3) for j in range(3))
        sets = {p: {i for i in range(3) if p[i]} for p in profiles}
        live = [p for p in profiles if allowed(extend(H, sets[p]), lam, mu)
                and known.get(canon(extend(H, sets[p])), 0) > 0]
        nrm = {p: 1 - qf(u[p], u[p]) for p in live}
        for p in live:
            if nrm[p] < 0:
                fails.append((c, 'negative projected norm', p))
        for l in range(0, L + 1):
            if l > 0 and P is None:
                break
            M = []
            for p in live:
                row = []
                for q in live:
                    val = known[canon(extend(H, sets[p]))] * (nrm[p] ** l if l else 1) if p == q else Fr(0)
                    for e in (0, 1):
                        F = extend(extend(H, sets[p]), sets[q] | ({3} if e else set()))
                        if not allowed(F, lam, mu):
                            continue
                        if l == 0:
                            K = Fr(1)
                        else:
                            w = (alpha if e else beta) - qf(u[p], u[q])
                            N2 = nrm[p] * nrm[q]
                            K = sum(P[l][j] * w ** j * N2 ** ((l - j) // 2) for j in range(l % 2, l + 1, 2))
                        val += K * x0[idx5[canon(F)]]
                    row.append(val)
                M.append(row)
            ok, worst = psd(M)
            nblocks += 1
            if not ok:
                fails.append((c, l, float(worst[0])))
    if verbose:
        print(f'srg({v},{k},1,2) theta={theta} n={n}: 5-vertex counts all fixed; {nblocks} exact blocks '
              f'(degrees 0..{L}): ' + ('PASSES' if not fails else f'FAILS {fails}'))
    return fails


def main():
    L = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    for v, k in [(243, 22), (99, 14)]:
        D = 1 + 4 * (k - 2)
        rt = math.isqrt(D)
        rr, ss = (-1 + rt) // 2, (-1 - rt) // 2
        g = (k + rr * (v - 1)) // (rr - ss)
        f = v - 1 - g
        for theta, n in ((rr, f), (ss, g)):
            run(v, k, theta, n, L)


if __name__ == '__main__':
    main()
