"""Master families containing the (lambda,mu)=(1,2) family, and the mechanism filters."""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
from feasibility import *
from math import gcd, isqrt
import sympy as sp

print('=== A. lambda = mu - 1 ("Moore-type" master family): Delta | 16 mu^2 - 1 ===')
for mu in range(1, 7):
    lam = mu - 1; rows = []
    for k in range(mu + 1, 10**7):
        D2 = 4 * k - 4 * mu + 1
        d = isqrt(D2)
        if d * d != D2: continue
        if d > 16 * mu * mu - 1: break
        p = params_from_k(k, lam, mu)
        if p is None: continue
        ok, info = srg_feasible(*p)
        if ok: rows.append((d, p, info))
    print(f'mu={mu} (16mu^2-1={16*mu*mu-1}={sp.factorint(16*mu*mu-1)}):')
    for d, p, info in rows:
        print(f'   Delta={d:5d}  {p}  {info}')

print('\n=== B. mu = 2, lambda = q-2, k = n(q-1): SRGs with Hamming-ball parameters |B_2(H(n,q))| ===')
for q in range(2, 6):
    print(f'q={q}:')
    for n in range(2, 3000):
        p = (1 + n*(q-1) + n*(n-1)//2*(q-1)**2, n*(q-1), q-2, 2)
        ok, info = srg_feasible(*p)
        v = p[0]; fv = sp.factorint(v)
        sp_ok = (len(fv) == 1 and q in fv) or (len(fv) == 1 and list(fv)[0] ** 0 and sp.perfect_power(v) and sp.factorint(q).keys() == fv.keys())
        if ok or sp_ok:
            print(f'   n={n:5d} {p}  feasible={ok}  {info if ok else ""}  v={fv}  v power of q? {sp_ok}')
        if n > 600 and q == 2: break

print('\n=== C. The five (1,2) parameter sets and the mechanism filters ===')
for d in [1, 3, 7, 9, 21, 63]:
    k = (d*d + 7)//4; n = k//2; v = (k*k + 2)//2
    rad_ok = all(d % p == 0 for p in sp.factorint(v))
    pow3 = sp.factorint(v).keys() <= {3}
    lloyd = d % 3 == 0
    sq = srg_feasible(v // 3, k - 2, 1, 6) if v % 3 == 0 else (False, 'v not div by 3')
    print(f'Delta={d:2d} n={n:4d} v={v:7d}={dict(sp.factorint(v))}  Lloyd(3|Delta)={lloyd}  v=3^m:{pow3}  rad(v)|Delta:{rad_ok}  '
          f'spread quotient srg({v//3},{k-2},1,6) feasible: {sq[0]} ({sq[1]})   7|v:{v%7==0}')

print('\n=== D. spread-quotient filter over all odd Delta (lambda=1, mu=2 counting only, no Delta|63) ===')
good = []
for d in range(1, 20001, 2):
    k = (d*d + 7)//4
    if (d*d + 7) % 4: continue
    v = (k*k + 2)//2
    if v % 3: continue
    vq, kq = v//3, k - 2
    D2 = 25 + 4*(kq - 6)
    assert D2 == d*d
    num = 2*kq + (vq - 1)*(1 - 6)
    if num % d == 0 and ((vq - 1) - num//d) % 2 == 0:
        good.append(d)
print('odd Delta <= 20000 for which srg(v/3,k-2,1,6) has integral multiplicities:', good)

print('\n=== E. 7 never divides v = 2n^2+1 ; residues of 2n^2+1 mod 7:', sorted({(2*n*n+1) % 7 for n in range(7)}))
