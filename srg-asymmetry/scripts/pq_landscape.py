"""The partial-quadrangle landscape: every feasible PQ(s, t, mu) parameter set in Brouwer-Van Maldeghem's table,
grouped into families with fixed (lambda, mu) = (s - 1, mu), with
  - the integrality modulus of the family: for integral eigenvalues with r - s = d, multiplicities are integral
    only if d divides a constant N(lambda, mu) (15 for Moore graphs, 63 for lambda = 1, mu = 2); N = 0 means
    the family is infinite;
  - existence status from the table (! unique/known, + exists, - does not exist, ? open);
  - whether v is a power of s + 1 (needed for a linear representation of a cap, which is how every known PQ with
    s >= 2 that is not a generalized quadrangle arises);
  - the free primes (dividing r - s) and whether Theorem 9.12 certifies rigidity at every prime.
Usage: python3 pq_landscape.py book.txt
"""
import sys, re, math
from fractions import Fraction
import sympy as sp

d = sp.symbols('d')


def modulus(L, M):
    k = M + (d ** 2 - (L - M) ** 2) / sp.Integer(4)
    v = 1 + k + k * (k - L - 1) / sp.Integer(M)
    num, den = sp.fraction(sp.together(sp.expand(2 * k + (v - 1) * (L - M))))
    return int(abs(sp.Poly(num, d).eval(0)))


def prime_power_of(v, b):
    if b < 2:
        return False
    x = v
    while x % b == 0:
        x //= b
    return x == 1


def free_primes_and_rigid(v, k, L, M):
    disc = (L - M) ** 2 + 4 * (k - M)
    r = math.isqrt(disc)
    if r * r != disc:
        return None, None                                # conference-type (irrational) parameters
    primes = sorted(sp.factorint(r).keys())
    ok = True
    for p in primes:
        if p == 2:
            ok = False if (L - M) % 2 == 0 else ok      # 2 free and lambda - mu even: criterion never applies
            if (L - M) % 2 == 0:
                continue
        # Theorem 9.12 on the side of the complementary pair with smaller lambda + mu
        vb, kb = v, v - k - 1
        Lb, Mb = v - 2 * k + M - 2, v - 2 * k + L
        if not ((p > L + M and (v % p or M % p == 0)) or (p > Lb + Mb and (vb % p or Mb % p == 0))):
            ok = False
    return primes, ok


def main(path):
    rows = []
    for line in open(path):
        m = re.match(r'^\s*(\d*!|[+?\-−])\s*(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s', line)
        if m:
            mark = m.group(1).replace('−', '-'); mark = '!' if mark.endswith('!') else mark
            v, k, L, M = map(int, m.groups()[1:])
            rows.append((mark, v, k, L, M))
    seen = set(); pq = []
    for mark, v, k, L, M in rows:
        for (vv, kk, LL, MM) in ((v, k, L, M), (v, v - k - 1, v - 2 * k + M - 2, v - 2 * k + L)):
            s = LL + 1
            if MM < 1 or kk % s:
                continue
            t = kk // s - 1
            if t < 1 or MM > t + 1:
                continue
            if Fraction(1 + s * (t + 1)) + Fraction(s * s * t * (t + 1), MM) != vv:
                continue
            key = (vv, kk, LL, MM)
            if key in seen:
                continue
            seen.add(key)
            pq.append((mark, vv, kk, LL, MM, s, t))
    fam = {}
    for row in pq:
        fam.setdefault((row[3], row[4]), []).append(row)
    print(f'{len(rows)} table rows; {len(pq)} partial-quadrangle parameter sets (v up to the table bound)')
    print('family (lambda, mu): integrality modulus N; members [status v (s,t) v=power of s+1? free primes rigid?]')
    for (L, M) in sorted(fam):
        N = modulus(L, M)
        mem = []
        for mark, v, k, LL, MM, s, t in sorted(fam[(L, M)], key=lambda r: r[1]):
            fp, rig = free_primes_and_rigid(v, k, LL, MM)
            gq = ' GQ' if MM == t + 1 else ''
            mem.append(f"{mark}{v}(s={s},t={t}{gq}{', pow' if prime_power_of(v, s + 1) else ''}"
                       f"{', fp=' + ','.join(map(str, fp)) if fp else ', conf'}{', rigid' if rig else ''})")
        print(f'  ({L},{M}) N={N if N else "0 (infinite)"}: ' + '; '.join(mem))


if __name__ == '__main__':
    main(sys.argv[1])


def finite_family_members(L, M, table):
    """All members of a finite family (lambda, mu) = (L, M), N != 0: d | N, with integral v, multiplicities, t, and
    mu <= t + 1; status from the table when v is within its range."""
    N = modulus(L, M)
    out = []
    for dd in sp.divisors(N):
        disc = dd * dd
        num = disc - (L - M) ** 2
        if num % 4:
            continue
        k = M + num // 4
        s = L + 1
        if k <= 0 or k % s:
            continue
        t = k // s - 1
        if t < 1 or M > t + 1:
            continue
        vq = Fraction(1 + k) + Fraction(k * (k - L - 1), M)
        if vq.denominator != 1:
            continue
        v = int(vq)
        r, sm = Fraction(L - M + dd, 2), Fraction(L - M - dd, 2)
        if r.denominator != 1:
            continue
        f = Fraction((v - 1) * (-sm) - k, r - sm)          # multiplicity of r
        g = v - 1 - f
        if f.denominator != 1 or f <= 0 or g <= 0:
            continue
        # Krein conditions
        r, sm, f, g = int(r), int(sm), int(f), int(g)
        kr1 = (r + 1) * (k + r + 2 * r * sm) <= (k + r) * (sm + 1) ** 2
        kr2 = (sm + 1) * (k + sm + 2 * r * sm) <= (k + sm) * (r + 1) ** 2
        absb = v <= f * (f + 3) // 2 and v <= g * (g + 3) // 2
        status = table.get((v, k, L, M), 'beyond table' if v > 1300 else 'not in table')
        out.append((v, k, s, t, dd, status, kr1 and kr2, absb, prime_power_of(v, s + 1)))
    return N, out


if __name__ == '__main__' and len(sys.argv) > 2 and sys.argv[2] == 'families':
    table = {}
    for line in open(sys.argv[1]):
        m = re.match(r'^\s*(\d*!|[+?\-−])\s*(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s', line)
        if m:
            mark = m.group(1).replace('−', '-'); mark = '!' if mark.endswith('!') else mark; v, k, L, M = map(int, m.groups()[1:])
            table[(v, k, L, M)] = mark
            table[(v, v - k - 1, v - 2 * k + M - 2, v - 2 * k + L)] = mark
    print('Finite PQ families (N != 0) with lambda <= 3, mu <= 12: every member passing integrality, Krein, absolute bound')
    for L in range(0, 4):
        for M in range(1, 13):
            if modulus(L, M) == 0:
                continue
            N, mem = finite_family_members(L, M, table)
            mem = [x for x in mem if x[6] and x[7]]
            if not mem:
                continue
            print(f'  (lambda, mu) = ({L},{M}), N = {N}: ' + '; '.join(
                f'v={v} k={k} PQ({s},{t},{M}) r-s={dd} [{st}]{" pow" if pw else ""}' for v, k, s, t, dd, st, _, _, pw in mem))
