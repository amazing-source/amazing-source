"""Tightness of partial-quadrangle parameter sets: what the successful nonexistence proofs need.

For a PQ(s, t, mu) with collinearity graph srg(v, k, lambda = s - 1, mu), eigenvalues r > s' with multiplicities
f, g, this computes for every non-GQ parameter set with s >= 2 in the Brouwer-Van Maldeghem table (and the larger
members of the finite families):

  hidden dimensions (h_r, h_s): restrict the eigenspace E_theta to the closed neighbourhood N[x].  The vertex x
    depends on its neighbours (theta E e_x = sum of E e_a), and the Gram matrix of the k neighbour vectors has the
    eigenvalues 1 - u1 (mult (t+1)(s-1)), 1 + (s-1)u1 - s u2 (mult t) and 1 + (s-1)u1 + (k-s)u2 (mult 1), where
    u1 = theta/k, u2 = -(1 + theta)/(v - k - 1) are the cosines.  h_theta = mult(theta) - rank.  By FOUR_VERTEX
    Lemma 9 the graph is the local data at x plus a choice of an h_r-dimensional subspace R of the
    (h_r + h_s)-dimensional space K = ker N; it is determined by local data exactly when h_r = 0 or h_s = 0
    (then N[x] is a star complement: Bondarenko-Radchenko, Mohammadian-Tayfeh-Rezaie, Cameron's Theorem 5).
    The freedom is the Grassmannian Gr(h_r, h_r + h_s), of dimension h_r * h_s.
  gap: the smallest number of vertices beyond N[x] in a star complement, min(v - f, v - g) - (k + 1).
    Milosevic's computer proof for (57,14,1,4) needs a gap of 4.
  Hoffman: the coclique bound V = v(-s')/(k - s'); when integral, a coclique of that size makes the outside
    points the blocks of a 2-(V, K, mu) design with K = kV/(v - V) (Wilbrink-Brouwer, Lemma 2).
  grid slack: the (s+1) x (s+1) grid H (when mu >= 2) in Wilbrink-Brouwer's Lemma 1, generalised to
    sum_{z outside H} (d_z - a)(d_z - a - 1) = 2P - 2aE + a(a+1)(v - N) >= 0, minimised over integers a.
    Slack 0 forces every outside vertex to have a or a+1 neighbours in H.
Usage: python3 pq_tightness.py book.txt
"""
import sys, re, math
from fractions import Fraction
from pq_landscape import modulus, finite_family_members


def params(v, k, L, M):
    disc = (L - M) ** 2 + 4 * (k - M)
    d = math.isqrt(disc)
    if d * d != disc:
        return None
    r, sm = Fraction(L - M + d, 2), Fraction(L - M - d, 2)
    f = ((v - 1) * (-sm) - k) / (r - sm)
    g = v - 1 - f
    return r, sm, f, g


def local_rank(v, k, s, t, theta):
    u1 = Fraction(theta) / k
    u2 = -(1 + Fraction(theta)) / (v - k - 1)
    eig = [(1 - u1, (t + 1) * (s - 1)), (1 + (s - 1) * u1 - s * u2, t), (1 + (s - 1) * u1 + (k - s) * u2, 1)]
    return k - sum(m for e, m in eig if e == 0)


def slack(v, k, L, M, N, Medges, degs):
    E = k * N - 2 * Medges
    P = L * Medges + M * (N * (N - 1) // 2 - Medges) - sum(x * (x - 1) // 2 for x in degs)
    best = None
    for a in range(0, k + 1):
        val = 2 * P - 2 * a * E + a * (a + 1) * (v - N)
        if best is None or val < best[0]:
            best = (val, a)
    return best


def row(mark, v, k, L, M):
    s, t = L + 1, k // (L + 1) - 1
    pr = params(v, k, L, M)
    if pr is None:
        return None
    r, sm, f, g = pr
    hr = int(f) - local_rank(v, k, s, t, r)
    hs = int(g) - local_rank(v, k, s, t, sm)
    gap = min(v - f, v - g) - (k + 1)
    V = Fraction(v) * (-sm) / (k - sm)
    hoff = f'{V}'
    if V.denominator == 1 and V < v:
        K = Fraction(k) * V / (v - V)
        if K.denominator == 1 and K > 1 and Fraction(M) * (V - 1) / (K - 1) == k:
            hoff += f' -> 2-({V},{K},{M}) design'
        else:
            hoff += ' (no design)'
    else:
        hoff += ' (not integral)'
    if M >= 2:
        n = (s + 1) ** 2
        sl, a = slack(v, k, L, M, n, n * s, [2 * s] * n)
        grid = f'{sl}' + (f' (a={a}: tight)' if sl == 0 else '')
    else:
        grid = '-'
    return (f'{mark:>2} {v:>8} {k:>5} {L:>2} {M:>3} | PQ({s},{t},{M}) | r={r} s={sm} f={f} g={g} | '
            f'h=({hr},{hs}) Gr={hr * hs} gap={gap} | Hoffman {hoff} | grid slack {grid}')


def main(path):
    table = {}
    for line in open(path):
        m = re.match(r'^\s*(\d*!|[+?\-−])\s*(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s', line)
        if m:
            mark = m.group(1).replace('−', '-'); mark = '!' if mark.endswith('!') else mark
            v, k, L, M = map(int, m.groups()[1:])
            for key in ((v, k, L, M), (v, v - k - 1, v - 2 * k + M - 2, v - 2 * k + L)):
                table.setdefault(key, mark)
    pq = {}
    for (v, k, L, M), mark in table.items():
        s = L + 1
        if s < 2 or M < 1 or k % s:
            continue
        t = k // s - 1
        if t < 1 or M >= t + 1:                       # skip generalized quadrangles (mu = t + 1)
            continue
        if Fraction(1 + s * (t + 1)) + Fraction(s * s * t * (t + 1), M) != v:
            continue
        pq[(v, k, L, M)] = mark
    # larger members of the finite families (beyond the table)
    for L in range(0, 4):
        for M in range(1, 13):
            if modulus(L, M) == 0:
                continue
            _, mem = finite_family_members(L, M, table)
            for (v, k, s, t, dd, status, krein, absb, pw) in mem:
                if v > 1300 and krein and absb and M < t + 1 and (L >= 1 or (L, M) == (0, 1)):
                    pq.setdefault((v, k, L, M), '?')
    print('mark v k lambda mu | PQ(s,t,mu) | spectrum | hidden dims (h_r, h_s), Grassmannian dim, star-complement gap |'
          ' Hoffman bound | grid slack')
    for key in sorted(pq, key=lambda x: (x[2], x[3], x[0])):
        out = row(pq[key], *key)
        if out:
            print(out)
    # the moore graph for comparison, and the negative Latin square (g = k) families
    print('\nComparison: Moore srg(3250,57,0,1); the g = k families srg((n^2+3n-L)^2, n(n^2+3n-L+1), L, n(n+1))')
    print(row('?', 3250, 57, 0, 1).replace('grid slack -', ''))
    for L in range(0, 4):
        for n in range(1, 12):
            v = (n * n + 3 * n - L) ** 2
            k = n * (n * n + 3 * n - L + 1)
            M = n * (n + 1)
            if k % (L + 1) or M >= k // (L + 1):
                continue
            mark = table.get((v, k, L, M), ' ')
            print(f'  L={L} n={n}: ' + row(mark, v, k, L, M))


if __name__ == '__main__':
    main(sys.argv[1])
