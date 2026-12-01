"""Conference two-graphs on 2|N| points invariant under an abelian group N of odd order acting semiregularly with two
orbits, for SQUARE p = 2|N| - 1, with the general Seidel matrix S = [[A, B], [B^T, D]].

For non-square p every character has B^(psi) != 0, which forces D = -A (the pure family of
abelian_torus_conference.py).  For p = q^2 a character may have B^(psi) = 0 and A^(psi), D^(psi) = +-q
independently, so D = -A is not forced.  The conditions are, for every character psi of N:
    A^(psi)^2 + |B^(psi)|^2 = p,   D^(psi)^2 = A^(psi)^2,   D^(psi) = -A^(psi) wherever B^(psi) != 0.
Meet in the middle: symmetric A by their squared spectra, then all B (B(0) = +1) streamed in chunks; for each
match, every admissible D is enumerated among the symmetric functions with the forced spectrum.
Descendants at x_0 and y_0 are tested for the 4-vertex condition and their automorphism groups.
Usage: python3 abelian_torus_square.py q1 q2      (N = Z_q1 x Z_q2; p = 2 q1 q2 - 1 must be a square)
"""
import sys, itertools, time
from math import isqrt
import numpy as np
import dc_conference_4vc as dc


def main(q1, q2, chunk=1 << 20):
    t0 = time.time()
    N = [(i, j) for i in range(q1) for j in range(q2)]
    n = len(N); p = 2 * n - 1; q = isqrt(p)
    assert q * q == p, 'p must be a square'
    idx = {g: k for k, g in enumerate(N)}
    neg = [idx[((-i) % q1, (-j) % q2)] for (i, j) in N]
    pairs = []; seen = {0}
    for k in range(1, n):
        if k in seen:
            continue
        pairs.append((k, neg[k])); seen |= {k, neg[k]}

    def fft(X):
        return np.fft.fft2(X.reshape(-1, q1, q2)).reshape(len(X), -1)
    Sym = []
    for bits in itertools.product((1, -1), repeat=len(pairs)):
        a = np.zeros(n)
        for (k1, k2), b in zip(pairs, bits):
            a[k1] = a[k2] = b
        Sym.append(a)
    Sym = np.array(Sym)
    FS = np.round(fft(Sym).real, 6)                        # symmetric => real spectrum
    ok = (FS ** 2 <= p + 1e-6).all(1)
    Sym, FS = Sym[ok], FS[ok]
    spec_index = {}                                       # exact spectrum -> symmetric function (for D lookup)
    for i, row in enumerate(FS):
        spec_index[tuple(np.round(row, 4))] = i
    targets = {}
    for i, row in enumerate(FS):
        targets.setdefault(tuple(np.round(p - row ** 2, 4)), []).append(i)
    print(f'N = Z_{q1} x Z_{q2}, p = {p}: {len(Sym)} admissible symmetric functions, {len(targets)} target |B|^2 '
          f'spectra ({time.time() - t0:.0f}s)', flush=True)
    sols = []
    total = 1 << (n - 1)                                  # B(0) = +1
    for start in range(0, total, chunk):
        ints = np.arange(start, min(total, start + chunk), dtype=np.int64)
        B = np.ones((len(ints), n), np.int8)
        B[:, 1:] = 1 - 2 * ((ints[:, None] >> np.arange(n - 1)) & 1).astype(np.int8)
        FB = fft(B.astype(float))
        PB = np.round(np.abs(FB) ** 2, 4)
        for r in range(len(B)):
            key = tuple(PB[r])
            if key not in targets:
                continue
            zero = PB[r] < 1e-6
            for i in targets[key]:
                fa = FS[i]
                # D^ = -A^ off the zero set of B^, +-A^ on it; enumerate sign patterns on the zero set
                zidx = np.where(zero)[0]
                for signs in itertools.product((1, -1), repeat=len(zidx)):
                    fd = -fa.copy()
                    for zz, sg in zip(zidx, signs):
                        fd[zz] = sg * fa[zz]
                    j = spec_index.get(tuple(np.round(fd, 4)))
                    if j is not None:
                        sols.append((Sym[i].astype(int), B[r].astype(int), Sym[j].astype(int), int(zero.sum())))
    print(f'  {len(sols)} solutions (A, B, D) ({time.time() - t0:.0f}s); with D != -A: '
          f'{sum(1 for a, b, d, z in sols if not (d == -a).all())}', flush=True)
    seen_forms = {}
    for a, b, d, z in sols:
        S = np.zeros((2 * n, 2 * n), np.int64)
        for g in range(n):
            for h in range(n):
                k = idx[((N[h][0] - N[g][0]) % q1, (N[h][1] - N[g][1]) % q2)]
                S[g, h] = a[k]; S[n + g, n + h] = d[k]; S[g, n + h] = b[k]; S[n + h, g] = b[k]
        if not (S @ S == p * np.eye(2 * n, dtype=np.int64)).all():
            print('  WARNING: S^2 != pI', flush=True); continue
        c = dc.canon(dc.descendant(S, 0))
        if c in seen_forms:
            continue
        cy = dc.canon(dc.descendant(S, n))
        if cy in seen_forms:
            continue
        seen_forms[c] = True
        info = [(dc.is4vc(dc.descendant(S, w)), dc.aut_order(dc.descendant(S, w))) for w in (0, n)]
        print(f'  two-graph #{len(seen_forms)} (zeros of B^: {z}, D = -A: {(d == -a).all()}): 4VC/|Aut| of '
              f'descendants at x_0, y_0: {info}', flush=True)
    print(f'done: {len(seen_forms)} two-graphs up to isomorphism of descendants ({time.time() - t0:.0f}s)', flush=True)


if __name__ == '__main__':
    main(int(sys.argv[1]), int(sys.argv[2]))
