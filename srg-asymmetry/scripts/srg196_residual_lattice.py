"""The residual lattice of a putative diamond-free srg(196,39,2,9) = PQ(3,12,9)  (PQ_NONEXISTENCE.md §8.1).

Fix a vertex x.  In the (-10)-eigenspace (dimension 48) the 39 neighbour vectors span a 39-dimensional subspace W
(their Gram matrix has eigenvalues 49/39, 49/156, 100/39, none zero), so W-perp is 9-dimensional.  For a
non-neighbour u let z_u be the component of x_u orthogonal to W.  With
    l = number of lines through x met by both u and w,   c = number of common neighbours of u and w in N(x),
the claim checked here, exactly in rational arithmetic, is
    (624/49) <z_u, z_w> = kappa - l - c,   kappa = 21 if u = w,  5 if u ~ w,  9 if u !~ w.
So y_u = (sqrt(624)/7) z_u are 156 vectors of norm 3 spanning an integral lattice of rank 9.
Usage: python3 srg196_residual_lattice.py
"""
import random
from fractions import Fraction as F
import sympy as sp

V, K, MU, S = 196, 39, 9, -10
AL = sp.Rational(S, K)                       # cosine for adjacent vertices
BE = -(1 + sp.Integer(S)) / (V - K - 1)      # cosine for non-adjacent vertices


def main(trials=300, seed=7):
    G = sp.Matrix(39, 39, lambda i, j: 1 if i == j else (AL if i // 3 == j // 3 else BE))
    print('local Gram eigenvalues:', {e: m for e, m in G.eigenvals().items()})
    Ginv = G.inv()
    rnd = random.Random(seed)

    def mu_set():                              # one point on each of 9 of the 13 lines through x
        return {3 * L + rnd.randrange(3) for L in rnd.sample(range(13), 9)}

    def b(A):
        return sp.Matrix([AL if a in A else BE for a in range(39)])
    ok = True
    for t in range(trials):
        A = mu_set(); B = set(A) if t % 3 == 0 else mu_set()
        l = len({a // 3 for a in A} & {a // 3 for a in B}); c = len(A & B)
        proj = (b(A).T * Ginv * b(B))[0]
        cases = [(21, 1)] if A == B else [(5, AL), (9, BE)]
        for kappa, cos in cases:
            if sp.Rational(624, 49) * (cos - proj) != kappa - l - c:
                ok = False
                print('mismatch', l, c, kappa)
    print(f'(624/49)<z_u,z_w> = kappa - l - c verified exactly on {trials} random pairs: {ok}')
    print('consequences: norm 3; |kappa - l - c| <= 3, so l + c >= 6 for non-adjacent and l + c <= 8 for adjacent pairs;')
    print('  sum_u y_u y_u^T = (624/49)(196/48) I = 52 I (tight frame), hence 52 L* is contained in L.')


if __name__ == '__main__':
    main()
