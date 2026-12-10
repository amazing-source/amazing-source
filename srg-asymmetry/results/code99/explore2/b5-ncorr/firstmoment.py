import math
O=2670.0; al=1.683
lo=math.log(O,7); la=math.log(al,7)
def f(K,n): return K*lo+K*(K-1)/2*la-(K-n)*(K-n+1)/2 if K>=n else K*lo+K*(K-1)/2*la
for n in range(0,7):
    fs=[f(K,n) for K in range(0,61)]
    Kstar=max(K for K in range(61) if fs[K]>=0 and all(fs[j]>=0 for j in range(K+1)))
    pk=max(range(61),key=lambda K:fs[K])
    print(f"n={n} (g={36+n}): first K with E<1: {Kstar+1}; peak at K={pk} log10E={fs[pk]*math.log10(7):.1f}; K=10: {fs[10]*math.log10(7):.1f}, K=20: {fs[20]*math.log10(7):.1f}, K=60: {fs[60]*math.log10(7):.0f}")
