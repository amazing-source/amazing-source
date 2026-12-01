"""Conference two-graphs on 50 points developed over a group of order 50 acting regularly WITHOUT switching:
S_{x,y} = f(x^-1 y), f(1) = 0, f = +-1 otherwise, f(g^-1) = f(g), F^2 = 49*1 in Z[G].

This is the mechanism of the bent counterexample (a two-graph whose group is regular, so every descendant can be
asymmetric).  Proposition 9.16 needs v - 1 to be a square (here 49); Proposition 9.18 excludes abelian and
(generalized) dihedral G.  Of the five groups of order 50 that leaves G = Z5 x D5, searched here completely.

Write f0(a, r) = f(a, r) on N = Z5 x Z5 (D5 rotations) and f1(a, r) = f(a, r*tau).  With c = FT(f0) and
d = FT(f1) on Z5^2, F^2 = 49 is equivalent to: for every frequency (j, k)
    c(j,k)^2 + |d(j,k)|^2 = 49   and   d(j,k) * (c(j,k) + c(j,-k)) = 0.
Meet in the middle: 2^12 symmetric f0, 2^15 f1 (f1(-a, r) = f1(a, r)).
Usage: python3 regular50_conference.py
"""
import itertools, time
import numpy as np
import dc_conference_4vc as dc


def elements():
    return [(a, r, s) for s in range(2) for a in range(5) for r in range(5)]


def mul(x, y):
    a1, r1, s1 = x; a2, r2, s2 = y
    return ((a1 + a2) % 5, (r1 + (r2 if s1 == 0 else -r2)) % 5, (s1 + s2) % 2)


def inv(x):
    a, r, s = x
    return ((-a) % 5, (-r) % 5, 0) if s == 0 else ((-a) % 5, r, 1)


def main():
    t0 = time.time()
    G = elements(); idx = {g: i for i, g in enumerate(G)}
    # free variables of f0: inverse pairs in Z5^2 minus 0; of f1: orbits {(a,r), (-a,r)}
    pairs0 = []; seen = {(0, 0)}
    for a in range(5):
        for r in range(5):
            if (a, r) in seen:
                continue
            pairs0.append(((a, r), ((-a) % 5, (-r) % 5))); seen |= {(a, r), ((-a) % 5, (-r) % 5)}
    orbs1 = []; seen = set()
    for a in range(5):
        for r in range(5):
            if (a, r) in seen:
                continue
            orbs1.append(((a, r), ((-a) % 5, r))); seen |= {(a, r), ((-a) % 5, r)}
    assert len(pairs0) == 12 and len(orbs1) == 15
    F0 = []
    for bits in itertools.product((1, -1), repeat=12):
        z = np.zeros((5, 5))
        for (u, w), b in zip(pairs0, bits):
            z[u] = z[w] = b
        F0.append(z)
    F0 = np.array(F0)
    C = np.fft.fft2(F0)                                  # c(j,k); real up to rounding
    assert np.abs(C.imag).max() < 1e-9
    C = np.round(C.real, 6)
    Cneg = C[:, :, (-np.arange(5)) % 5]                   # c(j,-k)
    ok = (C ** 2 <= 49 + 1e-6).all((1, 2)) & ((np.abs(C ** 2 - 49) < 1e-6) | (np.abs(C + Cneg) < 1e-6)).all((1, 2))
    targets = {}
    for i in np.where(ok)[0]:
        targets.setdefault(tuple(np.round(49 - C[i] ** 2, 4).ravel()), []).append(i)
    print(f'{ok.sum()} admissible f0 of 4096, {len(targets)} distinct required |d|^2 spectra', flush=True)
    F1 = []
    for bits in itertools.product((1, -1), repeat=15):
        z = np.zeros((5, 5))
        for (u, w), b in zip(orbs1, bits):
            z[u] = z[w] = b
        F1.append(z)
    F1 = np.array(F1)
    D = np.fft.fft2(F1)
    PD = np.round(np.abs(D) ** 2, 4).reshape(len(F1), -1)
    sols = []
    for t in range(len(F1)):
        key = tuple(PD[t])
        for i in targets.get(key, []):
            # second condition: d (c(j,k) + c(j,-k)) = 0 is implied (c+c(-k) = 0 wherever c^2 != 49, i.e. d != 0)
            sols.append((i, t))
    print(f'{len(sols)} candidate (f0, f1) pairs ({time.time() - t0:.0f}s)', flush=True)
    found = {}
    n_ok = 0
    for i, t in sols:
        f = np.zeros(50, np.int64)
        for a in range(5):
            for r in range(5):
                f[idx[(a, r, 0)]] = F0[i][a, r]; f[idx[(a, r, 1)]] = F1[t][a, r]
        S = np.zeros((50, 50), np.int64)
        for x in G:
            ix = inv(x)
            for y in G:
                S[idx[x], idx[y]] = f[idx[mul(ix, y)]]
        assert (S == S.T).all()
        if not (S @ S == 49 * np.eye(50, dtype=np.int64)).all():
            continue
        n_ok += 1
        A = dc.descendant(S, idx[(0, 0, 0)])
        c = dc.canon(A)
        if c in found:
            continue
        found[c] = True
        print(f'  two-graph #{len(found)}: descendant 4VC {dc.is4vc(A)}, |Aut(descendant)| = {dc.aut_order(A)}, '
              f'|Aut(two-graph)| >= 50 ({time.time() - t0:.0f}s)', flush=True)
    print(f'done: {n_ok} matrices with S^2 = 49 I, {len(found)} distinct descendants ({time.time() - t0:.0f}s)', flush=True)


if __name__ == '__main__':
    main()
