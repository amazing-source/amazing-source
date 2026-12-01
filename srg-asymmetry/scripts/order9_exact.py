"""Exact order-9 parametrisation for srg(2N^2+1, 2N, 1, 2) by multimodular elimination.

The order-9 identities read A9 y9 = B9 (1, p), with A9 integer (5311 unknowns) and B9 rational (the exact
order-8 solution in its 9 free parameters p, local_counting.py).  For several 62-bit primes we row-reduce [A9 | B9]
mod p (python-flint nmod_mat), check that the pivot structure agrees, combine by CRT and recover rationals by
rational reconstruction; the result is verified modulo fresh primes.
Output (pickle): keys9, pivots, free columns, and exact matrices Y0 (r x (1+F)), K (r x nfree) with
    y9[pivots] = Y0 (1, p) - K y9[free],
plus any consistency conditions (linear forms in (1, p) that must vanish).
Usage: python3 order9_exact.py N out.pkl
"""
import sys, time, pickle
from fractions import Fraction
from math import gcd, isqrt
import flint
import local_counting as lc
from certify_twist import exact_affine

PRIMES = [(1 << 62) - 57, (1 << 62) - 87, (1 << 62) - 117, (1 << 62) - 143, (1 << 62) - 153, (1 << 62) - 167,
          (1 << 62) - 171, (1 << 62) - 195, (1 << 62) - 203, (1 << 62) - 273, (1 << 62) - 299, (1 << 62) - 315]


def system(N):
    n, k = 2 * N * N + 1, 2 * N
    types8, allkeys8, idx8, aff, F, q6, _ = exact_affine(N, 8)
    types, ext = lc.build_types(9)
    keys9 = list(types[9]); i9 = {key: i for i, key in enumerate(keys9)}
    m = 9
    rowsA, rowsB = [], []
    for key, (adj, aut) in types[8].items():
        lst = ext[key]; base = m * aut
        c0, cl = aff[idx8[key]]
        yH = [c0] + list(cl)
        conds = [(lambda A: True, Fraction(1))]
        for s in range(8):
            deg = bin(adj[s]).count('1')
            conds.append((lambda A, s=s: (A >> s) & 1, Fraction(k - deg, n - m + 1)))
        for s in range(8):
            for t in range(s + 1, 8):
                cn = bin(adj[s] & adj[t]).count('1'); c = 1 if (adj[s] >> t) & 1 else 2
                conds.append((lambda A, s=s, t=t: (A >> s) & 1 and (A >> t) & 1, Fraction(c - cn, n - m + 1)))
        for cond, fac in conds:
            row = {}
            for A, k2 in lst:
                if cond(A):
                    j = i9[k2]; row[j] = row.get(j, 0) + types[9][k2][1]
            rowsA.append(row)
            rowsB.append([base * fac * v for v in yH])
    return keys9, rowsA, rowsB, F


def modp(fr, p):
    return (fr.numerator % p) * pow(fr.denominator % p, -1, p) % p


def rref_mod(rowsA, rowsB, nA, F, p):
    nrow = len(rowsA); ncol = nA + 1 + F
    M = flint.nmod_mat(nrow, ncol, p)
    for i, (ra, rb) in enumerate(zip(rowsA, rowsB)):
        for j, v in ra.items():
            M[i, j] = v % p
        for j, v in enumerate(rb):
            if v:
                M[i, nA + j] = modp(v, p)
    R, rank = M.rref()
    piv = []
    r = 0
    for j in range(ncol):
        if r < rank and int(R[r, j]) != 0:
            piv.append(j); r += 1
    return R, rank, piv


def ratrec(a, m):
    """Rational reconstruction of a mod m with |num|, den <= sqrt(m/2); None if it fails."""
    bound = isqrt(m // 2)
    r0, r1 = m, a % m
    s0, s1 = 0, 1
    while r1 > bound:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        s0, s1 = s1, s0 - q * s1
    if s1 == 0 or abs(s1) > bound:
        return None
    if s1 < 0:
        r1, s1 = -r1, -s1
    if gcd(r1, s1) != 1:
        return None
    return Fraction(r1, s1)


def main(N, out):
    t0 = time.time()
    keys9, rowsA, rowsB, F = system(N)
    nA = len(keys9)
    print(f'N = {N}: {len(rowsA)} identities, {nA} unknowns, {F} order-8 parameters ({time.time() - t0:.0f}s)', flush=True)
    residues = []; mod = 1; piv0 = None; rec = None
    for it, p in enumerate(PRIMES):
        R, rank, piv = rref_mod(rowsA, rowsB, nA, F, p)
        pivA = [j for j in piv if j < nA]; pivB = [j for j in piv if j >= nA]
        print(f'  prime {it}: rank {rank}, pivots in A {len(pivA)}, consistency pivots {len(pivB)} '
              f'({time.time() - t0:.0f}s)', flush=True)
        if piv0 is None:
            piv0 = piv
            free = [j for j in range(nA) if j not in set(pivA)]
        elif piv != piv0:
            print('  pivot structure differs: unlucky prime, skipped', flush=True); continue
        r = len(pivA)
        # residues of the entries we need: free-column coefficients and B-part, for the A-pivot rows;
        # consistency rows (pivot in B part) give conditions on (1, p)
        vals = []
        for i in range(r):
            vals.extend(int(R[i, j]) for j in free)
            vals.extend(int(R[i, nA + j]) for j in range(1 + F))
        cons = []
        for i in range(r, rank):
            cons.extend(int(R[i, nA + j]) for j in range(1 + F))
        vals.extend(cons)
        if not residues:
            residues = vals; mod = p
        else:
            # CRT
            inv = pow(mod % p, -1, p)
            residues = [x + mod * (((v - x) * inv) % p) for x, v in zip(residues, vals)]
            mod *= p
        if it >= 1:
            new = [ratrec(x, mod) for x in residues]
            if all(v is not None for v in new) and rec is not None and new == rec:
                print(f'  reconstruction stable after {it + 1} primes', flush=True)
                break
            rec = new if all(v is not None for v in new) else None
    else:
        raise RuntimeError('reconstruction did not stabilise')
    r = len([j for j in piv0 if j < nA]); nf = len(free)
    K, Y0 = [], []
    pos = 0
    for i in range(r):
        K.append(rec[pos:pos + nf]); pos += nf
        Y0.append(rec[pos:pos + 1 + F]); pos += 1 + F
    cons = []
    while pos < len(rec):
        cons.append(rec[pos:pos + 1 + F]); pos += 1 + F
    # verification modulo two fresh primes
    for p in (2305843009213693951, (1 << 61) - 31):
        R, rank, piv = rref_mod(rowsA, rowsB, nA, F, p)
        ok = piv == piv0
        for i in range(r):
            for jj, j in enumerate(free):
                ok &= int(R[i, j]) == modp(K[i][jj], p)
            for j in range(1 + F):
                ok &= int(R[i, nA + j]) == modp(Y0[i][j], p)
        print(f'  verification mod fresh prime: {ok}', flush=True)
        assert ok
    pivA = [j for j in piv0 if j < nA]
    maxden = max(max(x.denominator for x in row) for row in K + Y0)
    print(f'  exact: {r} pivots, {nf} free, {len(cons)} consistency conditions; max denominator {maxden} '
          f'({time.time() - t0:.0f}s)', flush=True)
    pickle.dump(dict(N=N, keys9=keys9, pivots=pivA, free=free, K=K, Y0=Y0, cons=cons, F=F), open(out, 'wb'))


if __name__ == '__main__':
    main(int(sys.argv[1]), sys.argv[2])
