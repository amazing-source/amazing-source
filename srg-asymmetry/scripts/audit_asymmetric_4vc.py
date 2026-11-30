"""Independent audit of scripts/verify_asymmetric_4vc.py (FOUR_VERTEX.md section 9).

f = h_4^10 (Polujan-Pott), F(x,y) = f(x) + f(y) + x0*(y0+y1) on F_2^10 x F_2^10.
Every finite fact is re-derived by a route different from the certificate's:
 (1) F is bent: full Walsh transform on 2^20 points.
 (2) The identity behind Theorem B for F itself: |G_hat_{zz'}| = 2^10 at random pairs.
 (3) R_f(a) = {b : D_a D_b f constant}, from second derivatives (not from sums of rows).
 (4) Aut(Gamma_f) by nauty: order, linearity, stabilisers of x0 and x0+x1, and whether
     some element carries one form to the other.
 (5) Gamma_F and Gamma_{f+f} have the same binary code (rank of degree-2 ANF of rows).
 (6) Orbits of Aut(Gamma_f) on pairs of linear forms: the number of pairwise
     non-isomorphic asymmetric graphs f(x)+f(y)+l(x)m(y) (Proposition 9.2).
Needs numpy and nauty's dreadnaut (used through fourvc_scan.generators). About 12 minutes.
"""
import itertools, os, random, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fourvc_scan import generators

CODE = '3nbrkdcktp5euatcfbbrevhk'
N = 1024


def base_function():
    flags = ''.join(f'{int(c, 32):05b}' for c in CODE)
    terms = [sum(1 << i for i in t)
             for t, b in zip(itertools.combinations(range(10), 3), flags) if b == '1']
    x = np.arange(N)
    f = np.zeros(N, dtype=np.int64)
    for t in terms:
        f ^= ((x & t) == t).astype(np.int64)
    return f


def fwht(a):
    a = a.astype(np.int64).copy()
    h, n = 1, len(a)
    while h < n:
        a = a.reshape(-1, 2 * h)
        lo, hi = a[:, :h].copy(), a[:, h:].copy()
        a[:, :h], a[:, h:] = lo + hi, lo - hi
        a = a.reshape(-1)
        h *= 2
    return a


def big_table(f, coupled):
    z = np.arange(1 << 20, dtype=np.int64)
    x, y = z & 1023, z >> 10
    v = f[x] ^ f[y]
    if coupled:
        v = v ^ ((x & 1) & ((y & 1) ^ ((y >> 1) & 1)))
    return v


def gf2_rank(P):
    P = P.copy()
    r = 0
    for c in range(P.shape[1] * 8):
        byte, bit = divmod(c, 8)
        mask = np.uint8(0x80 >> bit)
        idx = np.nonzero((P[r:, byte] & mask) != 0)[0]
        if len(idx) == 0:
            continue
        p = r + idx[0]
        P[[r, p]] = P[[p, r]]
        sel = np.nonzero((P[:, byte] & mask) != 0)[0]
        P[sel[sel != r]] ^= P[r]
        r += 1
    return r


def anf_rows(Ft):
    """Degree <= 2 ANF of every row r_z(w) = F(z+w)+F(z)+F(w), packed: one row per z."""
    z = np.arange(1 << 20, dtype=np.int64)
    pts = [1 << i for i in range(20)] + \
          [(1 << i) | (1 << j) for i, j in itertools.combinations(range(20), 2)]
    cols = {w: (Ft[z ^ w] ^ Ft ^ Ft[w]).astype(np.uint8) for w in pts}
    out = [cols[1 << i] for i in range(20)]
    out += [cols[(1 << i) | (1 << j)] ^ cols[1 << i] ^ cols[1 << j]
            for i, j in itertools.combinations(range(20), 2)]
    return np.packbits(np.stack(out, axis=1), axis=1)


def automorphism_group(f):
    idx = np.arange(N)
    A = (f[np.bitwise_xor.outer(idx, idx)] ^ f[:, None] ^ f[None, :])[1:, 1:].astype(np.int64)
    np.fill_diagonal(A, 0)
    gens = [[0] + [g[v - 1] + 1 for v in range(1, N)] for g in generators(A)]
    grp = {tuple(range(N))}
    frontier = [tuple(range(N))]
    while frontier:
        new = []
        for h in frontier:
            for g in gens:
                c = tuple(g[h[i]] for i in range(N))
                if c not in grp:
                    grp.add(c)
                    new.append(c)
        frontier = new
    return list(grp)


def par(v):
    return bin(v).count('1') & 1


def main():
    f = base_function()
    assert set(np.abs(fwht(1 - 2 * f)).tolist()) == {32} and f[0] == 0

    Fz = big_table(f, True)
    W = fwht(1 - 2 * Fz)
    print('(1) |Walsh values| of F on F_2^20:', sorted(set(np.abs(W).tolist())))

    Fs = 1 - 2 * Fz
    zz = np.arange(1 << 20)
    rng = random.Random(5)
    ok = True
    for _ in range(4):
        a, b = rng.randrange(1, 1 << 20), rng.randrange(1, 1 << 20)
        ok &= set(np.abs(fwht(Fs * Fs[zz ^ a] * Fs[zz ^ b])).tolist()) == {1024}
    print('(2) |G_hat| = 2^10 at 4 random pairs on F_2^20:', ok)

    x = np.arange(N)
    R = []
    for a in range(N):
        Da = f ^ f[x ^ a]
        R.append({b for b in range(N) if (Da ^ Da[x ^ b]).min() == (Da ^ Da[x ^ b]).max()})
    sizes = {}
    for a in range(1, N):
        sizes[len(R[a])] = sizes.get(len(R[a]), 0) + 1
    H = [a for a in range(1, N) if len(R[a]) > 4]
    basis = []
    for v in H:
        for bv in basis:
            v = min(v, v ^ bv)
        if v:
            basis.append(v)
    seen, todo = {H[0]}, [H[0]]
    while todo:
        a = todo.pop()
        for b in H:
            if b not in seen and b not in R[a]:
                seen.add(b)
                todo.append(b)
    print('(3) |R_f| sizes', dict(sorted(sizes.items())), '| |H| =', len(H), 'rank', len(basis),
          '| non-R graph on H connected:', len(seen) == len(H))

    grp = automorphism_group(f)
    basis_pts = [1 << i for i in range(10)]
    lin = all(all(p[a ^ b] == p[a] ^ p[b] for a in range(N) for b in basis_pts) for p in grp)
    l0 = lambda v: v & 1
    m0 = lambda v: (v & 1) ^ ((v >> 1) & 1)
    fix_l = sum(all(l0(p[v]) == l0(v) for v in range(N)) for p in grp)
    fix_m = sum(all(m0(p[v]) == m0(v) for v in range(N)) for p in grp)
    l_to_m = sum(all(m0(p[v]) == l0(v) for v in range(N)) for p in grp)
    print(f'(4) |Aut(Gamma_f)| = {len(grp)}, all linear: {lin}; fixing x0: {fix_l}; '
          f'fixing x0+x1: {fix_m}; carrying x0 to x0+x1: {l_to_m}')

    PF, P0 = anf_rows(Fz), anf_rows(big_table(f, False))
    print('(5) rank_2 Gamma_F =', gf2_rank(PF), ' rank_2 Gamma_{f+f} =', gf2_rank(P0),
          ' joint rank =', gf2_rank(np.vstack([PF, P0])))

    def image(a, p):
        s = {p[v] for v in range(1, N) if par(a & v)}
        for b in range(1, N):
            if {v for v in range(1, N) if par(b & v)} == s:
                return b
        raise SystemExit('automorphism not linear')
    orbit, free = {}, []
    for a in range(1, N):
        ims = [image(a, p) for p in grp]
        if ims.count(a) == 1:
            free.append(a)
        orbit[a] = frozenset(ims)
    pairs = sum(1 for a in free for b in free if b not in orbit[a])
    print(f'(6) forms with trivial stabiliser: {len(free)} '
          f'({len({orbit[a] for a in free})} orbits); admissible ordered pairs (l,m): {pairs}; '
          f'pairwise non-isomorphic asymmetric graphs: {pairs // (2 * len(grp) ** 2)}')


if __name__ == '__main__':
    main()
