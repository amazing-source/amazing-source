import sys, itertools, numpy as np
R='/home/user/amazing-source/srg-asymmetry/scripts'
src=open(R+'/code99_twisted147.py').read().split("def verify")[0]
src=src.replace("from ortools.sat.python import cp_model","")
ns={}; exec(src,ns)
mul=ns['mul']; X=ns['X']; E1=ns['E1']
# vertices: elements of group; adjacency a~b iff a^-1 b in X
elems={E1}; fr=[E1]
while fr:
    n=[]
    for a in fr:
        for x in X:
            b=mul(a,x)
            if b not in elems: elems.add(b); n.append(b)
    fr=n
elems=sorted(elems); idx={e:i for i,e in enumerate(elems)}
n=len(elems); A=np.zeros((n,n),int)
for a in elems:
    for x in X: A[idx[a],idx[mul(a,x)]]=1
assert (A==A.T).all() and A.sum(1).max()==14
def pairs_from(A,v,x):
    N=[u for u in range(len(A)) if A[v,u]]
    xp=[u for u in N if A[x,u]]; assert len(xp)==1; xp=xp[0]
    pts=[u for u in N if u not in (x,xp)]
    # lines: pair adjacent points
    P=[];used=set()
    for u in pts:
        if u in used: continue
        w=[t for t in pts if A[u,t] and t not in used and t!=u]; assert len(w)==1
        P+= [u,w[0]]; used|={u,w[0]}
    pi={p:i for i,p in enumerate(P)}
    def star(c):
        S=[None]*12
        for u in range(len(A)):
            if A[c,u] and u not in (v,x,xp) and not (u in N):
                ps=[p for p in P if A[u,p]]; assert len(ps)==1,(ps)
                S[pi[ps[0]]]=u
        return S
    SX,SXP=star(x),star(xp)
    mu=[SX.index([t for t in SX if A[SX[P_],t]][0]) for P_ in range(12)]
    nu=[SXP.index([t for t in SXP if A[SXP[P_],t]][0]) for P_ in range(12)]
    phi=[SXP.index([t for t in SXP if A[SX[P_],t]][0]) for P_ in range(12)]
    return mu,nu,phi,P,SX,SXP
if __name__=="__main__":
    v=idx[E1]; out=[]
    Nv=[u for u in range(n) if A[v,u]]
    for x in Nv[:14]:
        mu,nu,phi,P,SX,SXP=pairs_from(A,v,x)
        out.append(" ".join(map(str,mu+nu+phi)))
    open('g147_pairs.txt','w').write("\n".join(out)+"\n"); print(len(out),out[0])
