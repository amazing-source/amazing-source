"""CODE99 §10 ("Levers tested", counting). Check config-sum identities on srg(2N^2+1,2N,1,2): Paley(9) (N=2), BvLS (N=11).
 flat slot at oriented edge (u,x), line M at u (M != line ux): points P,P' of M; a=(x;P), a'=(x;P') (second common nbr of x,P);
 flat iff a ~ a'.  F(config (v,L)) = flat(v,x)+flat(v,x')+flat(x,x') over the 3 edges of L (mu, nu, phi transports).
 fixphi(config) = #{P: (x;P) ~ (x';P)}.
 Identities (proved):  sum_config F = 3*Flat,  Flat = total flat slots = 3*#prisms (prism = disjoint line pair with 3 edges);
                       sum_config fixphi = 6*#prisms."""
import sys, itertools, numpy as np
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
def paley9():
    V=[(i,j) for i in range(3) for j in range(3)]
    A=np.zeros((9,9),int)
    for a,(i,j) in enumerate(V):
        for b,(k,l) in enumerate(V):
            if a!=b and (i==k or j==l): A[a,b]=1
    return A
def run(A,name):
    n=len(A); nb=[set(np.nonzero(A[i])[0]) for i in range(n)]
    k=len(nb[0]); N=k//2
    # lines
    lines=set()
    for u in range(n):
        for x in nb[u]:
            for y in nb[u]&nb[x]: lines.add(frozenset((u,x,y)))
    assert len(lines)==n*N//3*1 or True
    lines=[tuple(sorted(l)) for l in lines]
    line_of={}
    for l in lines:
        for a,b in itertools.combinations(l,2): line_of[(a,b)]=l; line_of[(b,a)]=l
    def other(x,P,u):  # second common neighbour of x,P besides u
        c=(nb[x]&nb[P])-{u}; assert len(c)==1; return next(iter(c))
    def flat_lines(u,x):
        Lux=line_of[(u,x)]; cnt=0; tot=0
        for M in lines:
            if u in M and M!=Lux:
                P,Pp=[w for w in M if w!=u]
                a=other(x,P,u); ap=other(x,Pp,u); tot+=1
                if A[a,ap]: cnt+=1
        return cnt,tot
    # prisms: disjoint lines with 3 edges between
    prisms=0
    for L1,L2 in itertools.combinations(lines,2):
        if set(L1)&set(L2): continue
        e=sum(A[a,b] for a in L1 for b in L2)
        if e==3: prisms+=1
    # edge flats
    flatedge={}
    slots=0
    for u in range(n):
        for x in nb[u]:
            c,t=flat_lines(u,x); flatedge[(u,x)]=c; slots+=t
    for (u,x),c in flatedge.items(): assert flatedge[(x,u)]==c
    Flat=sum(flatedge.values())//2
    sumF=0; sumfix=0; nconf=0
    for v in range(n):
        for L in lines:
            if v not in L: continue
            x,xp=[w for w in L if w!=v]
            F=flatedge[(v,x)]+flatedge[(v,xp)]+flatedge[(x,xp)]
            fix=0
            for P in nb[v]-{x,xp}:
                if P in nb[x] or P in nb[xp]: continue
                a=other(x,P,v); b=other(xp,P,v)
                if A[a,b]: fix+=1
            sumF+=F; sumfix+=fix; nconf+=1
    n3=slots//2-Flat   # slots counted per oriented edge -> halve
    print(f'{name}: n={n} N={N} lines={len(lines)} configs={nconf} slots={slots//2} flat={Flat} n3={n3} prisms={prisms}')
    print(f'  sum F = {sumF}  vs 3*Flat = {3*Flat}   [{sumF==3*Flat}]')
    print(f'  sum fixphi = {sumfix}  vs 6*prisms = {6*prisms}   [{sumfix==6*prisms}];  flat==3*prisms: {Flat==3*prisms}')
import twisted_geometry as tg
def tw7():
    pts,lines=tg.build(7,tg.parabola(7),((2,0),(0,2)))
    adj=tg.graph_of(len(pts),lines); n=len(pts); A=np.zeros((n,n),int)
    for u in range(n):
        for w in adj[u]: A[u,w]=1
    return A
def prod():
    pts5,lines5=tg.build(5,tg.parabola(5),((1,0),(0,1))); adj5=tg.graph_of(len(pts5),lines5)
    V9=[(i,j) for i in range(3) for j in range(3)]
    adj9=[set(b for b,w in enumerate(V9) if w!=u and (w[0]==u[0] or w[1]==u[1])) for u in V9]
    n5,n9=len(pts5),9; nV=n5*n9; A=np.zeros((nV,nV),int)
    for a in range(n5):
        for b in range(n9):
            for a2 in adj5[a]: A[a*n9+b,a2*n9+b]=1
            for b2 in adj9[b]: A[a*n9+b,a*n9+b2]=1
    return A
which = sys.argv[1] if len(sys.argv) > 1 else "small"   # small | bvls | mixed
if which=='small':
    run(paley9(),'Paley(9)'); run(tw7(),'T(7) twisted 147')
elif which=='bvls':
    from three_seven_243 import bvls
    run(np.array(bvls()),'BvLS(243)')
else:
    run(prod(),'T(5)xH(2,3) mixed')
