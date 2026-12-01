"""Conference two-graphs on 2|N| points invariant under an abelian group N of odd order acting semiregularly
with two orbits X, Y (a group of odd order always acts without switching, so an invariant Seidel matrix exists).

S = [[A, B], [B^T, -A]] with A, B in Z[N], A symmetric with A(0) = 0, entries +-1 otherwise.
S^2 = (2|N| - 1) I  <=>  psi(A)^2 + |psi(B)|^2 = 2|N| - 1 for every character psi of N.
Meet in the middle on power spectra: all symmetric A, then all B streamed in chunks.
Descendants at x_0 and y_0 are tested for the 4-vertex condition and their automorphism groups.
Usage: python3 abelian_torus_conference.py q1 q2      (N = Z_q1 x Z_q2)
"""
import sys, itertools, time
import numpy as np
import dc_conference_4vc as dc


def main(q1, q2, chunk=1 << 20):
    t0 = time.time()
    N = [(i, j) for i in range(q1) for j in range(q2)]
    n = len(N); v1 = 2 * n - 1
    idx = {g: k for k, g in enumerate(N)}
    neg = [idx[((-i) % q1, (-j) % q2)] for (i, j) in N]
    pairs = []; seen = {0}
    for k in range(1, n):
        if k in seen:
            continue
        pairs.append((k, neg[k])); seen |= {k, neg[k]}

    def spec(X):                                   # |psi(X)|^2 for all characters, rows of X are functions on N
        Z = X.reshape(-1, q1, q2)
        return np.round(np.abs(np.fft.fft2(Z)) ** 2, 4).reshape(len(X), -1)
    As = []
    for bits in itertools.product((1, -1), repeat=len(pairs)):
        a = np.zeros(n)
        for (k1, k2), b in zip(pairs, bits):
            a[k1] = a[k2] = b
        As.append(a)
    As = np.array(As)
    PA = spec(As)
    ok = (PA <= v1 + 1e-6).all(1)
    As, PA = As[ok], PA[ok]
    targets = {}
    for i, row in enumerate(PA):
        targets.setdefault(tuple(np.round(v1 - row, 4)), []).append(i)
    print(f'N = Z_{q1} x Z_{q2}: {len(As)} admissible A, {len(targets)} distinct target spectra '
          f'({time.time() - t0:.0f}s)', flush=True)
    sols = []
    total = 1 << n
    for start in range(0, total, chunk):
        ints = np.arange(start, min(total, start + chunk), dtype=np.int64)
        B = 1 - 2 * ((ints[:, None] >> np.arange(n)) & 1).astype(np.int8)
        PB = spec(B.astype(float))
        for r in range(len(B)):
            key = tuple(PB[r])
            if key in targets:
                for i in targets[key]:
                    sols.append((As[i].astype(int), B[r].astype(int)))
    print(f'  {len(sols)} solution pairs (A, B) ({time.time() - t0:.0f}s)', flush=True)
    seen_forms = {}
    for a, b in sols:
        S = np.zeros((2 * n, 2 * n), np.int64)
        for g in range(n):
            for h in range(n):
                d = idx[((N[h][0] - N[g][0]) % q1, (N[h][1] - N[g][1]) % q2)]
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
    main(int(sys.argv[1]), int(sys.argv[2]))
