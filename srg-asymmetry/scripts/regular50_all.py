"""Brute-force check of Theorem 9.19 for all five groups of order 50: no f on G with f(1) = 0, f = +-1 elsewhere,
f(g^-1) = f(g) and F^2 = 49*1 in Z[G] (a conference two-graph on 50 points developed over G without switching;
switchings can always be removed, Theorem 9.19).

G = N x| <tau>, N abelian of order 25 (Z25 or Z5^2), tau acting on N by an involutive automorphism s:
  Z50 = (Z25, id), D25 = (Z25, -1), Z5 x Z10 = (Z5^2, id), Dih(Z5^2) = (Z5^2, -1), Z5 x D5 = (Z5^2, diag(1,-1)).
With f0 = f|N, f1(n) = f(n tau), c = FT(f0), d = FT(f1): F^2 = 49 iff for every character psi of N
    c(psi)^2 + |d(psi)|^2 = 49   and   d(psi) (c(psi) + c(psi o s)) = 0,
where f1 satisfies f1(s(n^-1)) = f1(n)  ((n tau)^-1 = s(n^-1) tau).  Meet in the middle over f0 and f1.
Usage: python3 regular50_all.py
"""
import itertools, time
import numpy as np


def run(name, N, s):
    t0 = time.time()
    n = len(N); idx = {g: i for i, g in enumerate(N)}
    neg = lambda g: tuple((-x) % m for x, m in zip(g, MOD[name]))
    # f0: symmetric, f0(0) = 0
    pairs = []; seen = {N[0]}
    for g in N[1:]:
        if g in seen:
            continue
        pairs.append((idx[g], idx[neg(g)])); seen |= {g, neg(g)}
    # f1 orbits under n -> s(n^-1)
    orbs = []; seen = set()
    for g in N:
        if g in seen:
            continue
        h = s(neg(g)); orbs.append(sorted({idx[g], idx[h]})); seen |= {g, h}
    shape = MOD[name]

    def fft(X):
        return np.fft.fftn(X.reshape((-1,) + shape), axes=tuple(range(1, len(shape) + 1))).reshape(len(X), -1)
    # character psi o s as a permutation of the flattened frequency index
    freqs = list(itertools.product(*[range(m) for m in shape]))
    fidx = {f: i for i, f in enumerate(freqs)}
    # (psi o s)(n) = psi(s(n)); for linear s on Z_m^k given by a matrix acting on coordinates, psi_f o s = psi_{s^T f}
    sperm = [fidx[sT(name, f)] for f in freqs]
    F0 = []
    for bits in itertools.product((1, -1), repeat=len(pairs)):
        z = np.zeros(n)
        for (i, j), b in zip(pairs, bits):
            z[i] = z[j] = b
        F0.append(z)
    F0 = np.array(F0)
    C = fft(F0); assert np.abs(C.imag).max() < 1e-9
    C = np.round(C.real, 6)
    Cs = C[:, sperm]
    ok = (C ** 2 <= 49 + 1e-6).all(1) & ((np.abs(C ** 2 - 49) < 1e-6) | (np.abs(C + Cs) < 1e-6)).all(1)
    targets = {}
    for i in np.where(ok)[0]:
        targets.setdefault(tuple(np.round(49 - C[i] ** 2, 4)), []).append(i)
    hits = 0
    total = 1 << len(orbs); chunk = 1 << 18
    for start in range(0, total, chunk):
        ints = np.arange(start, min(total, start + chunk), dtype=np.int64)
        bitsarr = 1 - 2 * ((ints[:, None] >> np.arange(len(orbs))) & 1)
        F1 = np.zeros((len(ints), n))
        for k, o in enumerate(orbs):
            for i in o:
                F1[:, i] = bitsarr[:, k]
        PD = np.round(np.abs(fft(F1)) ** 2, 4)
        if not targets:
            break
        for r in range(len(ints)):
            if tuple(PD[r]) in targets:
                hits += len(targets[tuple(PD[r])])
    print(f'{name}: {ok.sum()} admissible f0 of {len(F0)}; {len(orbs)} free bits for f1; {hits} solutions '
          f'({time.time() - t0:.0f}s)', flush=True)
    return hits


MOD = {'Z50': (25,), 'D25': (25,), 'Z5xZ10': (5, 5), 'Dih(Z5^2)': (5, 5), 'Z5xD5': (5, 5)}


def sT(name, f):
    if name in ('Z50', 'Z5xZ10'):
        return f
    if name in ('D25', 'Dih(Z5^2)'):
        return tuple((-x) % m for x, m in zip(f, MOD[name]))
    if name == 'Z5xD5':
        return (f[0], (-f[1]) % 5)


def act(name):
    if name in ('Z50', 'Z5xZ10'):
        return lambda g: g
    if name in ('D25', 'Dih(Z5^2)'):
        return lambda g: tuple((-x) % m for x, m in zip(g, MOD[name]))
    return lambda g: (g[0], (-g[1]) % 5)


if __name__ == '__main__':
    total = 0
    for name in MOD:
        N = list(itertools.product(*[range(m) for m in MOD[name]]))
        total += run(name, N, act(name))
    print(f'all five groups of order 50: {total} solutions (Theorem 9.19 predicts 0)', flush=True)
