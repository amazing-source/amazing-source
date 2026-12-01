"""Standard feasibility for SRG(v,k,lam,mu): integral multiplicities, Krein conditions, absolute bound."""
from fractions import Fraction as F
from math import isqrt

def srg_feasible(v, k, lam, mu, verbose=False):
    if not (0 < k < v - 1) or mu <= 0: return False, 'trivial'
    if k * (k - lam - 1) != mu * (v - k - 1): return False, 'counting'
    D2 = (lam - mu) ** 2 + 4 * (k - mu)
    d = isqrt(D2)
    if d * d != D2:
        # conference graph case
        if 2 * k + (v - 1) * (lam - mu) == 0:
            return True, 'conference'
        return False, 'irrational'
    r = F(lam - mu + d, 2); s = F(lam - mu - d, 2)
    if r.denominator != 1: return False, 'non-integral eigenvalue'
    f = F(1, 2) * ((v - 1) - F(2 * k + (v - 1) * (lam - mu), d))
    g = F(1, 2) * ((v - 1) + F(2 * k + (v - 1) * (lam - mu), d))
    if f.denominator != 1 or g.denominator != 1 or f <= 0 or g <= 0: return False, f'multiplicity f={f} g={g}'
    r, s, f, g = int(r), int(s), int(f), int(g)
    if (r + 1) * (k + r + 2 * r * s) > (k + r) * (s + 1) ** 2: return False, 'Krein 1'
    if (s + 1) * (k + s + 2 * r * s) > (k + s) * (r + 1) ** 2: return False, 'Krein 2'
    if v > f * (f + 3) // 2 or v > g * (g + 3) // 2: return False, 'absolute bound'
    return True, (r, s, f, g)

def params_from_k(k, lam, mu):
    num = k * (k - lam - 1)
    if num % mu: return None
    return (1 + k + num // mu, k, lam, mu)
