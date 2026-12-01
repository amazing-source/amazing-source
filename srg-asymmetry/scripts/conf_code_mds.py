"""Is the self-dual p-ary code of a conference two-graph MDS exactly for Paley?

For a conference two-graph on p + 1 points (p prime) with Seidel matrix S, S^2 = pI, so modulo p the rows of S
span a self-orthogonal code C_T of length p + 1; it has dimension (p + 1)/2, hence is self-dual.  It depends
only on the switching class up to monomial equivalence.  For Paley, C_T is a doubly extended Reed-Solomon code,
hence MDS.  By Ball's theorem (prime fields), an MDS code of length p + 1 over F_p is generalized Reed-Solomon.
So 'C_T MDS' is a natural algebraic stand-in for 'Paley'.
MDS <=> every set of (p+1)/2 columns of a generator matrix is independent.  We sample random column sets and
count singular minors (a random code fails with probability ~ 1/p per set).
Usage: python3 conf_code_mds.py p [samples]      (two-graphs from the double-circulant families)
"""
import sys, random
import numpy as np
import flint
import dc_conference_4vc as dc
import dc2_conference_sat as d2
import dc_conference_sat as d1


def code_generator(S, p):
    n = len(S)
    M = flint.nmod_mat(n, n, [int(x) % p for x in S.flatten()], p)
    R, rank = M.rref()
    G = [[int(R[i, j]) for j in range(n)] for i in range(rank)]
    return G, rank


def singular_fraction(G, p, samples, seed=1):
    rnd = random.Random(seed)
    k = len(G); n = len(G[0]); bad = 0
    for _ in range(samples):
        Z = rnd.sample(range(n), k)
        sub = flint.nmod_mat(k, k, [G[i][j] for i in range(k) for j in Z], p)
        if sub.det() == 0:
            bad += 1
    return bad


def two_graphs(p):
    out = []
    reps, units = d2.admissible_a(p)
    for a in reps:
        bs, _, _ = d2.solve_b(p, a, units, log_every=10 ** 9)
        out += [('pure', d2.seidel2(a, b)) for b in bs]
    reps, units = d1.admissible_a(p)
    for a in reps:
        bs, _, _ = d1.solve_b(p, a, units, log_every=10 ** 9)
        out += [('split', dc.seidel(p, a, b)) for b in bs]
    return out


def main(p, samples=3000):
    seen = set()
    for fam, S in two_graphs(p):
        D = dc.descendant(S, 0)
        c = dc.canon(D)
        if c in seen:
            continue
        seen.add(c)
        G, rank = code_generator(S, p)
        bad = singular_fraction(G, p, samples)
        print(f'p = {p} [{fam}]: |Aut(descendant)| = {dc.aut_order(D)}, 4VC {dc.is4vc(D)}, code dimension {rank}, '
              f'singular {(p + 1) // 2}-minors in {samples} samples: {bad}', flush=True)


if __name__ == '__main__':
    main(int(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 3000)
