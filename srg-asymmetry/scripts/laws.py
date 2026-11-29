"""
Invariants of strongly regular graphs that do not use the automorphism group, computed for every
graph of a family (symmetric and asymmetric alike), to look for laws that govern asymmetry.

Per graph:
  aut, orbits        |Aut| and number of vertex orbits (nauty) -- only used for comparison
  prank_p            rank over GF(p) of 2A - (lambda-mu)I (p odd) or A + rI (p = 2), for every prime p
                     dividing (r-s)^2.  These are the only p-ranks not fixed by the parameters.
  e_lam, e_mu        number of distinct values of  #edges inside N(u) cap N(v)  over edges / non-edges
                     (both 1  <=>  the 4-vertex condition)
  wl4                number of vertex classes after colour refinement started from those 4-vertex counts
  even4              number of 4-sets X such that every vertex outside X has an even number of
                     neighbours in X  (Godsil-McKay switching sets of size 4)
  swaps              valid "pair swaps": partitions X = X+ | X- of an even 4-set for which exchanging
                     the roles of the two pairs (a rank-2 trade, Wang-Qiu-Hu switching) gives a
                     strongly regular graph again; recorded as q (number of vertices that tell the two
                     pairs apart; the trade changes 4q vertex pairs) and the target graph.

usage: laws.py FAMILY [...]   -> results/laws_FAMILY.csv , results/pairswaps_FAMILY.csv
"""
import sys, os, csv, itertools, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twograph as tg


def primes_of(m):
    out = []; d = 2
    while d * d <= m:
        if m % d == 0:
            out.append(d)
            while m % d == 0: m //= d
        d += 1
    if m > 1: out.append(m)
    return out


def rank_mod_p(M, p):
    M = M.copy() % p
    n, m = M.shape; rank = 0
    for c in range(m):
        piv = None
        for r in range(rank, n):
            if M[r, c]: piv = r; break
        if piv is None: continue
        if piv != rank: M[[rank, piv]] = M[[piv, rank]]
        inv = pow(int(M[rank, c]), -1, p)
        M[rank] = (M[rank] * inv) % p
        nz = np.nonzero(M[:, c])[0]
        for r in nz:
            if r != rank: M[r] = (M[r] - M[r, c] * M[rank]) % p
        rank += 1
        if rank == n: break
    return rank


def four_vertex(A):
    n = len(A); Af = A.astype(np.float32)
    C = (Af[:, None, :] * Af[None, :, :]).reshape(n * n, n)       # C[(u,v), x] = A[u,x] A[v,x]
    e = ((C @ Af) * C).sum(1).reshape(n, n) / 2                   # edges inside N(u) cap N(v)
    return np.rint(e).astype(np.int64)


def refine(A, e):
    n = len(A)
    pair = A.astype(np.int64) * 100000 + e                        # colour of the ordered pair (u,v)
    col = [tuple(sorted(pair[u, v] for v in range(n) if v != u)) for u in range(n)]
    ids = {c: i for i, c in enumerate(sorted(set(col)))}; col = [ids[c] for c in col]
    while True:
        new = [(col[u], tuple(sorted((int(pair[u, v]), col[v]) for v in range(n) if v != u))) for u in range(n)]
        ids = {c: i for i, c in enumerate(sorted(set(new)))}; newc = [ids[c] for c in new]
        if len(set(newc)) == len(set(col)): return len(set(newc))
        col = newc


def even_4sets(A):
    """4-sets X with every outside vertex having an even number of neighbours in X."""
    n = len(A)
    rows = [int(''.join(map(str, A[i][::-1])), 2) for i in range(n)]
    pairs = list(itertools.combinations(range(n), 2))
    R = np.array([rows[a] ^ rows[b] for a, b in pairs], dtype=np.uint64)
    PM = np.array([(1 << a) | (1 << b) for a, b in pairs], dtype=np.uint64)
    out = set()
    # bucket pairs by their XOR pattern restricted away from few positions: brute force over pair-pairs
    X = R[:, None] ^ R[None, :]
    M = PM[:, None] | PM[None, :]
    ok = ((X & ~M) == 0) & ((PM[:, None] & PM[None, :]) == 0)
    for i, j in zip(*np.nonzero(np.triu(ok, 1))):
        out.add(tuple(sorted(pairs[i] + pairs[j])))
    return sorted(out)


def is_srg(B, k, lam, mu):
    n = len(B); B2 = B @ B
    return np.array_equal(B2, k * np.eye(n, dtype=B.dtype) + lam * B + mu * (1 - np.eye(n, dtype=B.dtype) - B))


def main():
    for fam in sys.argv[1:]:
        n, k, lam, mu = map(int, fam.split('-'))
        disc = (lam - mu) ** 2 + 4 * (k - mu)                     # (r-s)^2
        ps = primes_of(disc)
        rint = None
        if int(round(disc ** 0.5)) ** 2 == disc:
            rint = ((lam - mu) + int(round(disc ** 0.5))) // 2
        D = min(2 * (k - lam - 1), 2 * (k - mu))
        mats = tg.read_g6(os.path.join(tg.G6, fam + '.g6'))
        full = mats; off = 0; suffix = ''
        if os.environ.get('LAWS_LIMIT'): mats = mats[:int(os.environ['LAWS_LIMIT'])]
        if os.environ.get('LAWS_SLICE'):           # "a:b" -> graphs a+1..b, written to a part file
            a, b = map(int, os.environ['LAWS_SLICE'].split(':')); mats = mats[a:b]; off = a; suffix = f'.part{a}'
        grp = tg.dreadnaut_groups(mats)
        pos = {}
        if not os.environ.get('LAWS_NOSWAP'):
            canon = tg.labelg([tg.to_g6(A) for A in full])
            pos = {c: i + 1 for i, c in enumerate(canon)}
        I = np.eye(n, dtype=np.int64)
        out = open(os.path.join(tg.RES, f'laws_{fam}.csv{suffix}'), 'w', newline=''); w = csv.writer(out)
        w.writerow(['family', 'index', 'aut', 'orbits'] + [f'prank_{p}' for p in ps] + ['e_lam', 'e_mu', 'wl4', 'even4', 'pairswaps', 'min_q'])
        swaps = []          # (graph index, X+, X-, q, new graph g6)
        for gi, A in enumerate(mats):
            A = A.astype(np.int64)
            pr = []
            for p in ps:
                M = (A + (rint % 2) * I) if p == 2 else (2 * A - (lam - mu) * I)
                pr.append(rank_mod_p(M, p))
            e = four_vertex(A)
            el = len(set(e[A == 1].tolist())); em = len(set(e[(A == 0) & (I == 0)].tolist()))
            wl = refine(A, e)
            ev = even_4sets(A)
            nsw = 0; minq = ''
            for X in ([] if os.environ.get('LAWS_NOSWAP') else ev):
                a0 = X[0]
                for other in X[1:]:
                    Xp = (a0, other); Xm = tuple(x for x in X if x not in Xp)
                    cp = A[:, Xp].sum(1); cm = A[:, Xm].sum(1)
                    inX = np.zeros(n, dtype=bool); inX[list(X)] = True
                    Ym = np.nonzero((cp == 2) & (cm == 0) & ~inX)[0]     # see all of X+, none of X-
                    Yp = np.nonzero((cp == 0) & (cm == 2) & ~inX)[0]
                    if len(Ym) != len(Yp) or len(Ym) == 0: continue
                    B = A.copy()
                    for x in X:
                        for y in list(Ym) + list(Yp):
                            B[x, y] ^= 1; B[y, x] ^= 1
                    if not is_srg(B, k, lam, mu): continue
                    q = len(Ym) + len(Yp); nsw += 1
                    minq = q if minq == '' else min(minq, q)
                    swaps.append((gi + 1, Xp, Xm, q, tg.to_g6(B.astype(np.uint8))))
            w.writerow([fam, gi + 1 + off, grp[gi][0], grp[gi][1]] + pr + [el, em, wl, len(ev), nsw, minq])
            if (gi + 1) % 2000 == 0: print(f'  {fam}: {gi + 1}/{len(mats)}', flush=True)
        out.close()
        # identify targets of the pair swaps
        if os.environ.get('LAWS_NOSWAP'):
            print(f'{fam}{suffix}: {len(mats)} graphs done', flush=True); continue
        with open(os.path.join(tg.RES, f'pairswaps_{fam}.csv'), 'w', newline='') as f:
            w = csv.writer(f); w.writerow(['family', 'index', 'aut', 'Xplus', 'Xminus', 'q', 'pairs_changed', 'swap_pairs_2D', 'target', 'target_aut'])
            if swaps:
                tc = tg.labelg([s[4] for s in swaps])
                for (gi, Xp, Xm, q, _), c in zip(swaps, tc):
                    t = pos.get(c, 0)
                    w.writerow([fam, gi, grp[gi - 1][0], '.'.join(map(str, Xp)), '.'.join(map(str, Xm)), q, 4 * q, 2 * D, t, grp[t - 1][0] if 0 < t <= len(grp) else ''])
        print(f'{fam}: {len(mats)} graphs, primes {ps}, pair swaps found {len(swaps)}', flush=True)


if __name__ == '__main__':
    main()
