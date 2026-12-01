"""Does translation invariance plus algebra (without rank 3) produce the 4-vertex condition in odd characteristic?

Pseudo-Paley graphs (Weng-Qiu-Wang-Xiang 2007): for a commutative presemifield (S, +, *) of odd order q,
D = {x*x : x != 0} is a Paley-type partial difference set and Cay(S, D) is a conference graph.  For a field this is
Paley (rank 3); for a proper semifield it is in general not rank 3.  Here S = Dickson's commutative semifield of
order 81 on F_9^2: (a, b)*(c, d) = (ac + j (bd)^3, ad + bc), j a non-square of F_9.  For a Cayley graph
eps(x, y) = eps(0, y - x), so the 4-vertex condition is: eps(0, d) constant on D and on the rest.
Compares Paley(81) and the Dickson pseudo-Paley graph; reports SRG check, the eps values, and |Aut| (nauty).
Usage: python3 pseudo_paley_4vc.py
"""
import itertools
import numpy as np
import dc_conference_4vc as dc

# F_9 = F_3[i]/(i^2 + 1); element (u, v) = u + v i
F9 = [(u, v) for u in range(3) for v in range(3)]
def f_add(x, y): return ((x[0] + y[0]) % 3, (x[1] + y[1]) % 3)
def f_mul(x, y): return ((x[0] * y[0] - x[1] * y[1]) % 3, (x[0] * y[1] + x[1] * y[0]) % 3)
def f_pow(x, k):
    r = (1, 0)
    for _ in range(k):
        r = f_mul(r, x)
    return r
ZERO = (0, 0)


def cayley(elems, add, neg, D):
    idx = {g: k for k, g in enumerate(elems)}
    n = len(elems); A = np.zeros((n, n), np.int64)
    Dset = set(D)
    for x in elems:
        for y in elems:
            if x != y and add(y, neg(x)) in Dset:
                A[idx[x], idx[y]] = 1
    return A


def eps_row0(A):
    a0 = A[0]
    B = A * np.outer(a0, a0)
    return ((A @ B) * A).sum(1) // 2           # eps(0, y) = (1/2) (A B A)_{yy}


def report(name, A):
    n = len(A); k = A.sum(1)
    A2 = A @ A
    lam = {int(A2[i, j]) for i in range(n) for j in range(n) if i != j and A[i, j]}
    mu = {int(A2[i, j]) for i in range(n) for j in range(n) if i != j and not A[i, j]}
    e = eps_row0(A)
    on = sorted({int(e[y]) for y in range(1, n) if A[0, y]}); off = sorted({int(e[y]) for y in range(1, n) if not A[0, y]})
    print(f'{name}: k = {set(k.tolist())}, lambda = {lam}, mu = {mu}; eps(0, .) on edges {on}, on non-edges {off}; '
          f'4VC (Cayley) {len(on) == 1 and len(off) == 1}; |Aut| = {dc.aut_order(A)}', flush=True)


def main():
    S = [(a, b) for a in F9 for b in F9]
    add = lambda x, y: (f_add(x[0], y[0]), f_add(x[1], y[1]))
    neg = lambda x: (f_mul((2, 0), x[0]), f_mul((2, 0), x[1]))
    # field F_81 as F_9[t]/(t^2 - g) with g a non-square of F_9: (a, b)(c, d) = (ac + g bd, ad + bc)
    nonsq = [x for x in F9 if x != ZERO and f_pow(x, 4) != (1, 0)]
    g = nonsq[0]
    field = lambda x, y: (f_add(f_mul(x[0], y[0]), f_mul(g, f_mul(x[1], y[1]))), f_add(f_mul(x[0], y[1]), f_mul(x[1], y[0])))
    frob = lambda x: f_pow(x, 3)
    for j in nonsq[:2]:
        dick = lambda x, y, j=j: (f_add(f_mul(x[0], y[0]), f_mul(j, frob(f_mul(x[1], y[1])))),
                                   f_add(f_mul(x[0], y[1]), f_mul(x[1], y[0])))
        # semifield check: no zero divisors
        nz = [x for x in S if x != (ZERO, ZERO)]
        assert all(dick(x, y) != (ZERO, ZERO) for x in nz for y in nz), 'zero divisor'
        for name, mul in (('Paley(81)', field), (f'Dickson pseudo-Paley(81), j = {j}', dick)):
            D = {mul(x, x) for x in nz}
            assert len(D) == 40, len(D)
            A = cayley(S, add, neg, D)
            report(name, A)


if __name__ == '__main__':
    main()
