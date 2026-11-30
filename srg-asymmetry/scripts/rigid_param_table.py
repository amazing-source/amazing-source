"""Feasible primitive srg parameters with n <= NMAX: which free primes are certified rigid by counting.
Free prime: p | r - s (integral case) or p | n (conference case).  Certification at odd p uses the side
(graph or complement) with smaller lambda + mu: needs lambda - mu odd and p > lambda + mu; if p | n and
p does not divide mu, the exceptional branch (h = 2 mu mod p) must be excluded by the two counts."""
import sys, math
from fractions import Fraction
NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 1300
def primes(m):
    out, d = [], 2
    while d * d <= m:
        while m % d == 0: out.append(d); m //= d
        d += 1
    if m > 1: out.append(m)
    return sorted(set(out))
def feasible():
    for n in range(5, NMAX + 1):
        for k in range(1, n - 1):
            for mu in range(1, k):
                if (k * (k - 1)) % mu and True: pass
                rem = k * (k - 1) - mu * (n - k - 1)
                # lambda from k(k - lambda - 1) = mu (n - k - 1)
                if (k * (k - 1) - mu * (n - k - 1)) % k: continue
                lam = (k * (k - 1) - mu * (n - k - 1)) // k
                if lam < 0 or lam >= k - 1: continue
                D = (lam - mu) ** 2 + 4 * (k - mu); sq = math.isqrt(D)
                if sq * sq == D:
                    if (lam - mu + sq) % 2: continue
                    r, s = (lam - mu + sq) // 2, (lam - mu - sq) // 2
                    fnum = -k * (s + 1) * (k - s); fden = (k + r * s) * (r - s)
                    if fden == 0 or fnum % fden: continue
                    f = fnum // fden; g = n - 1 - f
                    if f <= 0 or g <= 0: continue
                    if (r + 1) * (k + r + 2 * r * s) > (k + r) * (s + 1) ** 2: continue
                    if (s + 1) * (k + s + 2 * r * s) > (k + s) * (r + 1) ** 2: continue
                    if n > f * (f + 3) // 2 or n > g * (g + 3) // 2: continue
                    if k > n - 1 - k: continue          # one representative per complementary pair
                    yield (n, k, lam, mu, r, s, False)
                elif n == 4 * mu + 1 and k == 2 * mu and lam == mu - 1:
                    if not all(any(a * a + b * b == n for a in range(math.isqrt(n) + 1) for b in [math.isqrt(n - a * a)] if b * b == n - a * a) for _ in [0]):
                        continue
                    yield (n, k, lam, mu, None, None, True)
def comp(n, k, lam, mu): return (n - k - 1, n - 2 - 2 * k + mu, n - 2 * k + lam)
def certify(n, k, lam, mu, r, s, conf, p):
    sides = [(k, lam, mu), comp(n, k, lam, mu)]
    k, lam, mu = min(sides, key=lambda t: t[1] + t[2])
    if (lam - mu) % 2 == 0: return 'even'
    if p == 2: return 'even'
    if p <= lam + mu: return 'small'
    if n % p or mu % p == 0: return 'yes'
    inv2 = pow(2, -1, p)
    def L(res, lo): z = lo + ((res - lo) % p); return z
    L1 = L(((-lam - 3 * mu) * inv2) % p, -lam); L2 = L((-2 * mu) % p, -lam)
    surv = [h for h in range(1, k + 1) if (h - 2 * mu) % p == 0 and (mu - lam) * h >= L1 * h + L2 * (k - h)]
    if not surv: return 'yes'
    if surv == [k]:
        L3 = L((-mu) % p, 0); L4 = L(((lam - 3 * mu) * inv2) % p, 0)
        if L3 * (n - 1 - 2 * k) > k * (k - mu) - 2 * L4 * k: return 'yes'
        if n - 1 == 2 * k: return 'up to complement'
    return 'branch open'
rows = []
for (n, k, lam, mu, r, s, conf) in feasible():
    fp = primes(n) if conf else primes(r - s)
    res = {p: certify(n, k, lam, mu, r, s, conf, p) for p in fp}
    allok = all(v in ('yes', 'up to complement') for v in res.values())
    rows.append((n, k, lam, mu, conf, res, allok))
tot = len(rows); ok = [x for x in rows if x[6]]
print(f'feasible primitive parameter sets (one per complementary pair), n <= {NMAX}: {tot}')
print(f'certified rigid at every prime: {len(ok)}  (conference: {sum(1 for x in ok if x[4])}, integral: {sum(1 for x in ok if not x[4])})')
from collections import Counter
print('reasons at failing free primes:', Counter(v for x in rows for v in x[5].values() if v not in ('yes', 'up to complement')))
print('integral parameter sets certified at every prime:')
for (n, k, lam, mu, conf, res, allok) in ok:
    if not conf: print(f'  ({n},{k},{lam},{mu})  free primes: {res}')
print('conference parameter sets certified (n): ', [x[0] for x in ok if x[4]][:60])
