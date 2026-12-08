"""THREE_AND_SEVEN.md, section 3: the quotient rule for the family srg(2m^2+1, 2m, 1, 2).

An equitable partition of such a graph into induced copies of a smaller member (m0 lines per point;
m0 = 1 means a line, m0 = 2 a 3x3 grid) has a simple quotient graph of valency 2(m - m0) whose
eigenvalues lie in {2(m - m0), r - 2m0, s - 2m0}. This script lists every case for the five members,
checks the closed form srg(v/v0, 2(m-m0), (2m0-1)^2, 4m0^2+2), and checks the mod-7 trace rule.
Exact rational arithmetic throughout.

Run: python3 -I scripts/three_seven_quotients.py
"""
from fractions import Fraction as F
from math import isqrt

fam = {}
for m in range(2, 2000):
    d = isqrt(8 * m - 7)
    if d * d != 8 * m - 7:
        continue
    v, k = 2 * m * m + 1, 2 * m
    r, s = F(d - 1, 2), F(-d - 1, 2)
    f = -(k + (v - 1) * s) / (r - s)
    if f.denominator == 1:
        fam[m] = dict(v=v, k=k, r=r, s=s, f=f, g=v - 1 - f, d=d)
assert sorted(fam) == [2, 7, 11, 56, 497], fam
print("The family srg(2m^2+1, 2m, 1, 2) with integral multiplicities (m >= 2):")
for m, P in fam.items():
    print(f"  m={m:4d}  v={P['v']:7d}  k={P['k']:5d}  d=r-s={P['d']:3d}  r={P['r']}  s={P['s']}  "
          f"f={P['f']}  g={P['g']}  v mod 7={P['v'] % 7}  v mod 49={P['v'] % 49}  7|k: {P['k'] % 7 == 0}")
# 7 never divides v = 2m^2+1 (3 is not a square mod 7); 7 | k exactly for the three open members
assert all(P['v'] % 7 for P in fam.values())
assert [m for m, P in fam.items() if P['k'] % 7 == 0] == [7, 56, 497]
assert all(P['v'] % 49 == 1 for m, P in fam.items() if m % 7 == 0)
print("  checks: 7 never divides v; 7 | k exactly for m = 7, 56, 497; there v = 1 (mod 49).")


def srg_data(v, k, r, s):
    lam, mu = k + r * s + r + s, k + r * s
    f = -(k + (v - 1) * s) / (r - s)
    g = (v - 1) - f
    out = dict(lam=lam, mu=mu, f=f, g=g, integral=(f.denominator == 1 and g.denominator == 1))
    out["v_consistent"] = (mu == 0) or (1 + k + k * (k - lam - 1) / mu == v)
    out["krein"] = ((r + 1) * (k + r + 2 * r * s) <= (k + r) * (s + 1) ** 2 and
                    (s + 1) * (k + s + 2 * r * s) <= (k + s) * (r + 1) ** 2)
    return out


print("\nQuotients by equitable partitions into induced sub-members (block = member with m0 lines per point):")
for m, P in fam.items():
    for m0 in [1] + [x for x in fam if x < m]:
        v0 = 2 * m0 * m0 + 1                     # m0 = 1 gives 3: a line
        if P['v'] % v0:
            print(f"  v={P['v']:6d}  blocks of {v0:4d} (m0={m0}): impossible, {v0} does not divide {P['v']}")
            continue
        vq, kq = P['v'] // v0, 2 * (m - m0)
        rq, sq = P['r'] - 2 * m0, P['s'] - 2 * m0
        D = srg_data(F(vq), F(kq), rq, sq)
        assert D["lam"] == (2 * m0 - 1) ** 2 and D["mu"] == 4 * m0 * m0 + 2 and D["v_consistent"]
        # mod-7 trace rule for 7 | m: cells c-regular of size n0 need c = 3(1 - n0) (mod 7)
        if m % 7 == 0:
            rule = (2 * m0 - 3 * (1 - v0)) % 7 == 0
            assert rule == ((m0 % 7) in (0, 2))
            assert rule == D["integral"] or not rule      # the rule is necessary for integrality
        tag = "INTEGRAL" if D["integral"] else "not integral"
        print(f"  v={P['v']:6d}  blocks of {v0:4d} (m0={m0}): quotient srg({vq},{kq},{D['lam']},{D['mu']}), "
              f"eigenvalues {rq}^{D['f']} {sq}^{D['g']}  -> {tag}; Krein {'ok' if D['krein'] else 'FAILS'}")

print("\nClosed form: the quotient by m0-blocks is srg(v/v0, 2(m-m0), (2m0-1)^2, 4m0^2+2) in every case above.")
print("Mod-7 rule (7 | m): cells inducing c-regular graphs on n0 vertices need c = 3(1-n0) (mod 7);")
print("for sub-member blocks (c = 2m0, n0 = 2m0^2+1) this is m0 = 0 or 2 (mod 7): grids pass, lines and")
print("243-blocks fail.")
for n0, c, name in [(3, 2, "lines"), (9, 4, "3x3 grids"), (243, 22, "243-graphs"), (2, 1, "edges"),
                    (3, 0, "3-cocliques"), (4, 2, "induced 4-cycles"), (22, 0, "22-cocliques (Hoffman, 99 only)"),
                    (33, 2, "33-sets inducing 2-regular graphs"), (33, 9, "33-sets inducing 9-regular graphs")]:
    print(f"  {name:36s} n0={n0:3d} c={c:2d}: {'allowed' if (c - 3 * (1 - n0)) % 7 == 0 else 'excluded'} mod 7")
