"""Forced words of the Conway 99-graph code over GF(7), from srg counts only.
S = J-I-2A, C = rowspace S (A-side), D = C + <1> (dual-side, C+1 subset C^perp).
Words:  alpha S_u (+t1),  alpha S_u + beta S_v (+t1), 1-multiples.  Counted by composition."""
from collections import Counter
q = 7
def cls(x):
    x %= q
    return 0 if x == 0 else min(x, q - x)

def pair_classes(n, k, lam, mu, adj):
    sig = -1 if adj else 1           # S_uv
    c = lam if adj else mu
    uo = k - 1 - lam if adj else k - mu
    oth = n - 2 - c - 2 * uo
    # (size, S_u value, S_v value)
    return [(1, 0, sig), (1, sig, 0), (c, -1, -1), (uo, -1, 1), (uo, 1, -1), (oth, 1, 1)]

def forced(n=99, k=14, lam=1, mu=2):
    """returns (A, F): Counter over (n1,n2,n3) compositions -> number of distinct forced words
    in C (A) and in (C+<1>) \\ C (F).  n0 implicit."""
    A = Counter(); F = Counter()
    def comp(vals_sizes):
        c = [0, 0, 0, 0]
        for x, s in vals_sizes: c[cls(x)] += s
        return tuple(c[1:])
    # singles alpha S_u + t 1 : classes u(1): 0, nbrs(k): -1, others(n-1-k): +1
    for a in range(1, q):
        for t in range(q):
            cm = comp([(t, 1), (-a + t, k), (a + t, n - 1 - k)])
            (A if t == 0 else F)[cm] += n
    for t in range(1, q):
        F[comp([(t, n)])] += 1
    for adj, npairs in ((True, n * k // 2), (False, n * (n - 1 - k) // 2)):
        pc = pair_classes(n, k, lam, mu, adj)
        for a in range(1, q):
            for b in range(1, q):
                for t in range(q):
                    cm = comp([(a * su + b * sv + t, s) for (s, su, sv) in pc])
                    (A if t == 0 else F)[cm] += npairs
    return A, F

def hamming(Ac):
    H = Counter()
    for (n1, n2, n3), v in Ac.items(): H[n1 + n2 + n3] += v
    return dict(H)

if __name__ == '__main__':
    A, F = forced()
    for cm, v in sorted(A.items()):
        n1, n2, n3 = cm
        print('A', cm, 'wt', sum(cm), 'count', v, 'sum c^2 mod 7 =', (n1 + 4 * n2 + 2 * n3) % 7)
    print(len(F), 'F compositions; Hamming A:', hamming(A))
    print('Hamming F:', hamming(F))
