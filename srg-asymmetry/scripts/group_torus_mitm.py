"""Exhaustive search of conference two-graphs on 2|N| points invariant under a group N of odd order acting
semiregularly with two orbits (any N, abelian or not), by meet in the middle in the group algebra Z[N].

With M_F the N-invariant matrix F(g^-1 h), M_F M_G = M_{FG} and M_F^T = M_{F*} (F*(g) = F(g^-1)).  The Seidel
matrix is S = [[M_A, M_B], [M_B^T, M_D]] with A, D symmetric (A* = A, D* = D), A(1) = D(1) = 0, and
    S^2 = pI   <=>   A^2 + B B* = p,   A B + B D = 0,   B* B + D^2 = p      in Z[N].
The first condition is an exact integer identity: the nonabelian autocorrelation R_B = B B*,
R_B(h) = sum_u B(u) B(h^-1 u), must equal p*1 - A^2.  All symmetric A are tabulated by p*1 - A^2; all B with
B(1) = +1 (negating B gives an equivalent two-graph) are streamed in chunks and matched by hashing; for each
match D is found from B D = -A B (enumerating symmetric D when B is singular).  Descendants at x_1 and y_1 are
deduplicated by canonical form and tested for the 4-vertex condition and their automorphism groups.
Usage: python3 group_torus_mitm.py GROUP      (groups of group_torus_conference.py: Z7:Z3, Z9:Z3, Heis3, Z3^3, ...)
"""
import sys, time, itertools
import numpy as np
import dc_conference_4vc as dc
from group_torus_conference import group


def main(name, chunk=1 << 18):
    t0 = time.time()
    m, mul, inv, e = group(name)
    p = 2 * m - 1
    others = [g for g in range(m) if g != e]
    pairs = []; seen = set()
    for g in others:
        if g in seen:
            continue
        pairs.append((g, inv[g])); seen |= {g, inv[g]}
    hinv = np.array([[mul[inv[h], u] for u in range(m)] for h in range(m)])      # hinv[h, u] = h^-1 u
    ginvh = np.array([[mul[inv[g], h] for h in range(m)] for g in range(m)])     # ginvh[g, h] = g^-1 h

    def square(X):                     # (X X)(h) = sum_g X(g) X(g^-1 h), rows of X are functions on N
        out = np.zeros_like(X)
        for h in range(m):
            out[:, h] = (X * X[:, ginvh[:, h]]).sum(1)
        return out

    def autocorr(X):                   # (X X*)(h) = sum_u X(u) X(h^-1 u)
        out = np.zeros_like(X)
        for h in range(m):
            out[:, h] = (X * X[:, hinv[h]]).sum(1)
        return out

    def matrix(F):                     # M_F[g, h] = F(g^-1 h)
        return F[ginvh]
    Sym = []
    for bits in itertools.product((1, -1), repeat=len(pairs)):
        a = np.zeros(m, np.int64)
        for (g1, g2), b in zip(pairs, bits):
            a[g1] = a[g2] = b
        Sym.append(a)
    Sym = np.array(Sym)
    # admissible: eigenvalues of M_A in [-sqrt p, sqrt p] (B B* = p - A^2 is positive semidefinite)
    ev = np.array([np.linalg.eigvalsh(matrix(a).astype(float)) for a in Sym])
    ok = (np.abs(ev) <= np.sqrt(p) + 1e-9).all(1)
    As = Sym[ok]
    delta = np.zeros(m, np.int64); delta[e] = p
    T = delta - square(As)
    targets = {}
    for i, row in enumerate(T):
        targets.setdefault(tuple(row), []).append(i)
    tkeys = list(targets.keys()); tarr = np.array(tkeys, dtype=np.int64)
    rng = np.random.default_rng(2026)
    rvec = rng.integers(1, 1 << 20, size=m).astype(np.int64)
    htar = tarr @ rvec
    print(f'{name} (|N| = {m}, p = {p}): {len(As)} admissible A of {len(Sym)}, {len(targets)} distinct targets '
          f'({time.time() - t0:.0f}s)', flush=True)
    symidx = {tuple(a): i for i, a in enumerate(Sym)}
    matches = []
    rest = [g for g in range(m) if g != e]
    total = 1 << (m - 1)
    shifts = np.arange(m - 1)
    for start in range(0, total, chunk):
        ints = np.arange(start, min(total, start + chunk), dtype=np.int64)
        B = np.ones((len(ints), m), np.int64)
        B[:, rest] = 1 - 2 * ((ints[:, None] >> shifts) & 1)
        R = autocorr(B)
        hr = R @ rvec
        for r in np.where(np.isin(hr, htar))[0]:
            for ti in np.where(htar == hr[r])[0]:
                if (R[r] == tarr[ti]).all():
                    for i in targets[tkeys[ti]]:
                        matches.append((i, B[r].copy()))
    print(f'  {len(matches)} matches (A, B) with A^2 + BB* = p ({time.time() - t0:.0f}s)', flush=True)
    found = {}; nsol = 0
    for i, b in matches:
        a = As[i]
        MA, MB = matrix(a).astype(float), matrix(b).astype(float)
        # B D = -A B  <=>  M_B M_D = -M_A M_B ; solve for the function D via its matrix's first row (g = e)
        Ds = []
        if abs(np.linalg.det(MB)) > 1e-6:
            MD = -np.linalg.solve(MB, MA @ MB)
            d = np.rint(MD[e]).astype(np.int64)
            if np.allclose(MD, matrix(d)) and tuple(d) in symidx:
                Ds.append(d)
        else:
            for d in Sym:
                if np.allclose(MB @ matrix(d), -MA @ MB):
                    Ds.append(d)
        for d in Ds:
            S = np.block([[matrix(a), matrix(b)], [matrix(b).T, matrix(d)]]).astype(np.int64)
            if not (S @ S == p * np.eye(2 * m, dtype=np.int64)).all():
                continue
            nsol += 1
            c = dc.canon(dc.descendant(S, e))
            cy = dc.canon(dc.descendant(S, m + e))
            if c in found or cy in found:
                continue
            found[c] = True; found[cy] = True
            info = [(dc.is4vc(dc.descendant(S, w)), dc.aut_order(dc.descendant(S, w))) for w in (e, m + e)]
            print(f'  two-graph #{len(found) // 2 + (len(found) % 2)}: 4VC/|Aut| at x_1, y_1: {info} '
                  f'({time.time() - t0:.0f}s)', flush=True)
    ntg = len({k for k in found}) // 2
    print(f'done: {name}: {nsol} solutions (A, B, D), two-graphs up to descendant isomorphism listed above '
          f'({time.time() - t0:.0f}s)', flush=True)


if __name__ == '__main__':
    main(sys.argv[1])
