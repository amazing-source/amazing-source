"""Conference two-graphs on 2|N| points invariant under an abelian group N of odd order acting semiregularly
with two orbits X, Y (a group of odd order always acts without switching, so an invariant Seidel matrix exists).

S = [[A, B], [B^T, -A]] with A, B in Z[N], A symmetric with A(0) = 0, entries +-1 otherwise.
S^2 = (2|N| - 1) I  <=>  psi(A)^2 + |psi(B)|^2 = 2|N| - 1 for every character psi of N.
(For non-square p = 2|N| - 1 every character has B^(psi) != 0, which forces D = -A; for square p see
abelian_torus_square.py.)  Meet in the middle: all symmetric A, then all B with B(0) = +1 (negating B gives an equivalent two-graph)
streamed in chunks; the condition |B^|^2 = p - |A^|^2 is matched exactly as R_B = p*delta_0 - R_A on integer
autocorrelations (hashed).
Descendants at x_0 and y_0 are tested for the 4-vertex condition and their automorphism groups.
Usage: python3 abelian_torus_conference.py q1 q2 [q3 ...]      (N = Z_q1 x Z_q2 x ...)
"""
import sys, itertools, time
import numpy as np
import dc_conference_4vc as dc


def main(mods, chunk=1 << 19):
    t0 = time.time()
    mods = tuple(mods)
    N = list(itertools.product(*[range(q) for q in mods]))
    n = len(N); v1 = 2 * n - 1
    idx = {g: k for k, g in enumerate(N)}
    neg = [idx[tuple((-x) % q for x, q in zip(g, mods))] for g in N]
    pairs = []; seen = {0}
    for k in range(1, n):
        if k in seen:
            continue
        pairs.append((k, neg[k])); seen |= {k, neg[k]}

    axes = tuple(range(1, len(mods) + 1))

    def spec(X):                                   # |psi(X)|^2 for all characters, rows of X are functions on N
        F = np.fft.fftn(X.reshape((-1,) + mods), axes=axes)
        return (np.abs(F) ** 2).reshape(len(X), -1)

    def autocorr(X):                               # exact integer autocorrelation R_X(s) = sum_x X(x) X(x + s)
        F = np.fft.fftn(X.reshape((-1,) + mods), axes=axes)
        R = np.fft.ifftn(np.abs(F) ** 2, axes=axes).real
        return np.rint(R).astype(np.int64).reshape(len(X), -1)
    As = []
    for bits in itertools.product((1, -1), repeat=len(pairs)):
        a = np.zeros(n)
        for (k1, k2), b in zip(pairs, bits):
            a[k1] = a[k2] = b
        As.append(a)
    As = np.array(As)
    ok = (spec(As) <= v1 + 1e-6).all(1)
    As = As[ok]
    RA = autocorr(As)
    # |B^|^2 = p - |A^|^2  <=>  R_B = p*delta_0 - R_A  (exact integer vectors)
    delta = np.zeros(n, np.int64); delta[0] = v1
    targets = {}
    for i, row in enumerate(RA):
        targets.setdefault(tuple(delta - row), []).append(i)
    tarr = np.array(list(targets.keys()), dtype=np.int64)
    tkeys = list(targets.keys())
    name = ' x '.join(f'Z_{q}' for q in mods)
    print(f'N = {name}: {len(As)} admissible A, {len(targets)} distinct target autocorrelations '
          f'({time.time() - t0:.0f}s)', flush=True)
    sols = []
    rng = np.random.default_rng(12345)
    rvec = rng.integers(1, 1 << 20, size=n).astype(np.int64)
    htar = tarr @ rvec
    total = 1 << (n - 1)
    shifts = np.arange(n - 1)
    for start in range(0, total, chunk):
        ints = np.arange(start, min(total, start + chunk), dtype=np.int64)
        B = np.ones((len(ints), n), np.int8)
        B[:, 1:] = 1 - 2 * ((ints[:, None] >> shifts) & 1).astype(np.int8)
        RB = autocorr(B.astype(float))
        hrow = RB @ rvec
        for r in np.where(np.isin(hrow, htar))[0]:
            for ti in np.where(htar == hrow[r])[0]:
                if (RB[r] == tarr[ti]).all():
                    for i in targets[tkeys[ti]]:
                        sols.append((As[i].astype(int), B[r].astype(int)))
    print(f'  {len(sols)} solution pairs (A, B) ({time.time() - t0:.0f}s)', flush=True)
    seen_forms = {}
    for a, b in sols:
        S = np.zeros((2 * n, 2 * n), np.int64)
        for g in range(n):
            for h in range(n):
                d = idx[tuple((y - x) % q for x, y, q in zip(N[g], N[h], mods))]
                S[g, h] = a[d]; S[n + g, n + h] = -a[d]; S[g, n + h] = b[d]; S[n + h, g] = b[d]
        if not (S @ S == v1 * np.eye(2 * n, dtype=np.int64)).all():
            continue
        c = dc.canon(dc.descendant(S, 0))
        if c in seen_forms:
            continue
        cy = dc.canon(dc.descendant(S, n))
        if cy in seen_forms:
            continue
        seen_forms[c] = True
        info = [(dc.is4vc(dc.descendant(S, w)), dc.aut_order(dc.descendant(S, w))) for w in (0, n)]
        print(f'  two-graph #{len(seen_forms)}: 4VC/|Aut| of descendants at x_0, y_0: {info}', flush=True)
    print(f'done: {len(seen_forms)} two-graphs up to isomorphism of descendants ({time.time() - t0:.0f}s)', flush=True)


if __name__ == '__main__':
    main([int(x) for x in sys.argv[1:]])
