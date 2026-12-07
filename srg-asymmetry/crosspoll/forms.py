"""Every standard form of a strongly regular graph srg(v,k,lam,mu), with exact numbers, for checking route cards.

Writes objects/srg<v>.json.  Forms: the graph and its complement; the adjacency, Seidel and Laplacian spectra;
two-distance sets on spheres (one per eigenspace); the integral lattices they span; the partial quadrangle when
lam + 1 divides k (every edge in a unique clique of size lam + 2); local and second subconstituents; the critical
(sandpile) group order; the classical bounds; prime-order automorphisms known so far.
Usage: python3 -I forms.py
"""
import json
import math
import os
from fractions import Fraction as Fr


def factor(n):
    n, out, p = abs(n), {}, 2
    while p * p <= n:
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def srg_forms(v, k, lam, mu, known):
    d = math.isqrt((lam - mu) ** 2 + 4 * (k - mu))
    r, s = ((lam - mu) + d) // 2, ((lam - mu) - d) // 2
    f = Fr((v - 1) * (-s) - k, r - s)
    g = v - 1 - f
    assert f.denominator == 1 and r * f + s * g == -k
    f, g = int(f), int(g)
    F = {'parameters': {'v': v, 'k': k, 'lambda': lam, 'mu': mu},
         'identity': f'A^2 = {k}I + {lam}A + {mu}(J - I - A), i.e. A^2 + {mu - lam}A - {k - mu}I = {mu}J',
         'adjacency spectrum': {k: 1, r: f, s: g},
         'complement': [v, v - k - 1, v - 2 - 2 * k + mu, v - 2 * k + lam],
         'edges': v * k // 2, 'triangles': v * k * lam // 6,
         'seidel spectrum (S = J - I - 2A)': {v - 1 - 2 * k: 1, -1 - 2 * r: f, -1 - 2 * s: g},
         'laplacian spectrum': {0: 1, k - r: f, k - s: g}}
    tau = Fr((k - r) ** f * (k - s) ** g, v)
    F['spanning trees = critical group order'] = {'factored': {str(p): e for p, e in factor(tau.numerator).items()}}
    F['two-distance sets'] = []
    F['lattices'] = []
    for th, m in ((r, f), (s, g)):
        u1, u2 = Fr(th, k), Fr(-(1 + th), v - k - 1)
        F['two-distance sets'].append({'eigenvalue': th, 'dimension': m, 'points': v, 'cosines': [str(u1), str(u2)],
                                       'absolute bound m(m+3)/2': m * (m + 3) // 2,
                                       'relative bound (when it applies)': None})
        c = math.lcm(u1.denominator, u2.denominator)
        F['lattices'].append({'eigenvalue': th, 'rank': m, 'gram': f'{c}I + {c * u1}A + {c * u2}(J - I - A)',
                              'norm': c, 'products': [int(c * u1), int(c * u2)]})
    F['bounds'] = {'Hoffman independence = Lovasz theta': str(Fr(v * -s, k - s)), 'clique 1 - k/s': str(Fr(-k, s) + 1),
                   'Krein 1': [(r + 1) * (k + r + 2 * r * s), (k + r) * (s + 1) ** 2],
                   'Krein 2': [(s + 1) * (k + s + 2 * r * s), (k + s) * (r + 1) ** 2]}
    F['primes'] = {'r - s': factor(r - s), 'k - r': factor(k - r), 'k - s': factor(k - s), 'v': factor(v)}
    F['primes'] = {a: {str(p): e for p, e in b.items()} for a, b in F['primes'].items()}
    if k % (lam + 1) == 0:
        sp, tp = lam + 1, k // (lam + 1) - 1
        F['partial quadrangle'] = {'(s,t,mu)': [sp, tp, mu], 'points': v, 'lines': v * (tp + 1) // (sp + 1),
                                   'points per line': sp + 1, 'lines per point': tp + 1,
                                   'local graph': f'{tp + 1} disjoint K_{sp}',
                                   'note': 'lines = maximal cliques; holds when every edge lies in a unique '
                                           f'(lam+2)-clique (automatic for lam = 1)'}
    F['second subconstituent'] = {'vertices': v - k - 1, 'degree': k - mu}
    F['known'] = known
    return F


OBJECTS = {
    99: (99, 14, 1, 2, ['prime-order automorphisms: only 2 and 3 (Behbahani-Lam 2011)',
                        'Conway 99-graph problem: existence open']),
    196: (196, 39, 2, 9, ['diamond-free case = PQ(3,12,9): prime-order automorphisms only 2, 3 and fixed-point-free 7',
                          'no Frobenius group of order 21 (scripts/srg196_f21.py)',
                          'design branch: antipodal distance-regular 13-cover of K_49',
                          'rank condition: rank_2[1 + D] <= 9 at every vertex (SRG196_LEADS.md section 0)']),
}

if __name__ == '__main__':
    here = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(os.path.join(here, 'objects'), exist_ok=True)
    for name, (v, k, lam, mu, known) in OBJECTS.items():
        F = srg_forms(v, k, lam, mu, known)
        json.dump(F, open(os.path.join(here, 'objects', f'srg{name}.json'), 'w'), indent=1, default=str)
        print(f'srg{name}:', json.dumps({a: F[a] for a in ('adjacency spectrum', 'lattices', 'partial quadrangle')},
                                        default=str))
