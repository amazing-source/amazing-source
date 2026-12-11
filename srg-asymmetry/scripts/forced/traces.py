# Cycle counts c6, c7 for srg(1+2N^2, 2N, 1, 2) by trace decomposition: tr(A^L) = sum_H sub(H,G) * ew_L(H),
# where ew_L(H) = closed L-walks in H using every edge. Checked against brute force on N=2 (9) and N=11 (243).
from math import comb, isqrt
def ew(nv, edges, L):
    adj = {v: [] for v in range(nv)}
    for u, v in edges: adj[u].append(v); adj[v].append(u)
    E = frozenset(frozenset(e) for e in edges); cnt = 0
    def rec(start, cur, steps, used):
        nonlocal cnt
        if steps == L:
            if cur == start and used == E: cnt += 1
            return
        for w in adj[cur]: rec(start, w, steps + 1, used | {frozenset((cur, w))})
    for s in range(nv): rec(s, s, 0, frozenset())
    return cnt
K2=(2,[(0,1)]); P3=(3,[(0,1),(1,2)]); P4=(4,[(0,1),(1,2),(2,3)]); K13=(4,[(0,1),(0,2),(0,3)])
K3=(3,[(0,1),(1,2),(0,2)]); C4=(4,[(0,1),(1,2),(2,3),(3,0)]); C4p=(5,C4[1]+[(0,4)])
BOW=(5,[(0,1),(1,2),(0,2),(0,3),(3,4),(0,4)]); C6=(6,[(i,(i+1)%6) for i in range(6)])
K3p=(4,K3[1]+[(0,3)]); K3pp_same=(5,K3[1]+[(0,3),(0,4)]); K3pp_diff=(5,K3[1]+[(0,3),(1,4)]); K3path=(5,K3[1]+[(0,3),(3,4)])
C5=(5,[(i,(i+1)%5) for i in range(5)]); C5p=(6,C5[1]+[(0,5)]); HOUSE=(5,[(0,1),(1,2),(2,3),(3,0),(0,4),(1,4)])
TRISQ=(6,[(0,1),(1,2),(2,3),(3,0),(0,4),(4,5),(0,5)]); C7=(7,[(i,(i+1)%7) for i in range(7)])
def params(N):
    n, k = 1 + 2*N*N, 2*N; d = isqrt(4*k - 7); r, s = (-1 + d)//2, (-1 - d)//2
    f = (-(k) - s*(n - 1)) // (r - s); g = n - 1 - f
    E = n*k//2; T = n*N//3; sq = (comb(n,2) - E)//2
    tr = lambda L: k**L + f*r**L + g*s**L
    return n, k, E, T, sq, tr
def counts(N):
    n, k, E, T, sq, tr = params(N)
    sub6 = [(K2,E),(P3,n*comb(k,2)),(P4,E*(k-1)**2-3*T),(K13,n*comb(k,3)),(K3,T),(C4,sq),(C4p,4*(k-2)*sq),(BOW,n*comb(N,2))]
    rest6 = sum(c*ew(*H,6) for H,c in sub6); c6 = (tr(6) - rest6) // ew(*C6,6)
    c5 = (tr(5) - T*5*(6*(k-2)+6)) // 10; houses = 4*sq
    sub7 = [(K3,T),(K3p,T*3*(k-2)),(K3pp_same,T*3*comb(k-2,2)),(K3pp_diff,T*3*(k-2)**2),(K3path,T*3*(k-2)*(k-1)),
            (C5,c5),(C5p,5*(k-2)*c5-2*houses),(HOUSE,houses),(TRISQ,n*(n-1-k)*(N-2))]
    rest7 = sum(c*ew(*H,7) for H,c in sub7); c7 = (tr(7) - rest7) // ew(*C7,7)
    assert (tr(6)-rest6) % 12 == 0 and (tr(7)-rest7) % 14 == 0
    return c6, c7
for N, bf in ((2, (60, 72)), (11, (7466580, 127127880)), (7, None)):
    c6, c7 = counts(N)
    print(f"N={N:2d} n={1+2*N*N:3d}: 6-cycles {c6:,}  7-cycles {c7:,}" + (f"   brute force {bf[0]:,} / {bf[1]:,}  {'MATCH' if (c6,c7)==bf else 'MISMATCH'}" if bf else ""))
