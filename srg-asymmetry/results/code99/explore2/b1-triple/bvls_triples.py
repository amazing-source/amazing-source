"""Extract actual triples (line pair + star X_y) from the BvLS srg(243,22,1,2) and check the derived structure
(cross-structure counts of Task 1, rho/phi consistency, K bounds, lambda/mu exactness) with 11 lines, stars of size 20."""
import sys, random, numpy as np
sys.path.insert(0,'/home/user/amazing-source/srg-asymmetry/scripts')
from three_seven_243 import bvls
A=bvls().astype(np.int64); n=len(A)
nb=[set(np.nonzero(A[u])[0].tolist()) for u in range(n)]
random.seed(5)
def rank_mod(M,p=3):
    M=M.copy()%p; rows,cols=M.shape; rk=0
    for c in range(cols):
        pv=next((i for i in range(rk,rows) if M[i,c]),None)
        if pv is None: continue
        M[[rk,pv]]=M[[pv,rk]]; M[rk]=M[rk]*pow(int(M[rk,c]),-1,p)%p
        for i in np.nonzero(M[:,c])[0]:
            if i!=rk: M[i]=(M[i]-M[i,c]*M[rk])%p
        rk+=1
        if rk==rows: break
    return rk
F=(A+2*np.eye(n,dtype=np.int64))%3
tot=0;viol={}
def chk(name,ok):
    global viol; viol.setdefault(name,[0,0]); viol[name][0]+=1; viol[name][1]+= (not ok)
ranks=[]
for trial in range(40):
    v=random.randrange(n); Nv=sorted(nb[v]); mate={}
    for P in Nv:
        m=[Q for Q in Nv if Q in nb[P]]; assert len(m)==1; mate[P]=m[0]
    x=random.choice(Nv); xp=mate[x]
    pts=[P for P in Nv if P not in (x,xp)]   # 20 points
    y=random.choice(pts); yp=mate[y]
    D2=[u for u in range(n) if u!=v and u not in nb[v]]
    label={u:tuple(sorted(nb[u]&nb[v])) for u in D2}
    star=lambda p:[u for u in D2 if p in label[u]]
    Xx,Xxp,Xy=star(x),star(xp),star(y)
    assert len(Xx)==len(Xxp)==len(Xy)==20
    P_of=lambda u,p: [q for q in label[u] if q!=p][0]
    mu={P_of(u,x):P_of(w,x) for u in Xx for w in Xx if u!=w and w in nb[u]}
    nu={P_of(u,xp):P_of(w,xp) for u in Xxp for w in Xxp if u!=w and w in nb[u]}
    phi={P_of(u,x):P_of(w,xp) for u in Xx for w in Xxp if w in nb[u]}
    phinv={b:a for a,b in phi.items()}
    chk('mu invol',all(mu[mu[a]]==a and mu[a]!=a for a in mu) and len(mu)==20)
    chk('phi bijection',len(phi)==20 and len(set(phi.values()))==20)
    Yv=[u for u in Xy if x not in label[u] and xp not in label[u]]   # 18 new vertices
    chk('18 new',len(Yv)==18)
    ux=[u for u in Xy if x in label[u]][0]; uxp=[u for u in Xy if xp in label[u]][0]  # (x;y),(x';y)
    Pi=lambda u,Xs: sorted(P_of(w,Xs[0] and (x if Xs is Xx else xp)) for w in Xs if w in nb[u])
    # --- derived counts
    # (1) each Y has exactly 2 nbrs in X_x, 2 in X_x'
    chk('Y: 2 nbrs in X_x',all(len(nb[u]&set(Xx))==2 for u in Yv)); chk("Y: 2 nbrs in X_x'",all(len(nb[u]&set(Xxp))==2 for u in Yv))
    # (2) N_x(y,S) formulas
    ok=True
    for S in pts+[]:
        Xs=[u for u in Xx if P_of(u,x)==S][0]
        cnt=sum(1 for u in Yv if Xs in nb[u])
        if S==y: pred=1-(phi[S]==S)
        else: pred=2-(S==yp)-(mu[S]==y)-(phi[S]==y)
        # for S!=y, count over all of X_y incl shared vertices: Y part = pred - [mu S = y]... we define N_x(y,S)=#Y adjacent
        ok&= (cnt==pred)
    chk('N_x(y,S) formula',ok)
    ok=True
    for T in pts:
        Xs=[u for u in Xxp if P_of(u,xp)==T][0]
        cnt=sum(1 for u in Yv if Xs in nb[u])
        pred=(1-(phi[T]==T)) if T==y else 2-(T==yp)-(nu[T]==y)-(phinv[T]==y)
        ok&=(cnt==pred)
    chk("N_x'(y,T) formula",ok)
    # (3) rho consistency: (x;y)~(x';y) iff phi(y)=y ; (x;y)~Y_Q ... 
    chk('rho(x)=x\' iff phi(y)=y',(uxp in nb[ux])==(phi[y]==y))
    # (4) K bound: for S,T: #Y adj to both (x;S),(x';T) <= K(S,T)
    ok=True
    for S in pts:
        for T in pts:
            a=[u for u in Xx if P_of(u,x)==S][0]; b=[u for u in Xxp if P_of(u,xp)==T][0]
            cnty=len(nb[a]&nb[b]&set(Yv))
            Kt=(1-(S==T)) if phi[S]==T else 2-(S==T)-(phi[mu[S]]==T)-(phi[S]==nu[T])
            ok&=(cnty<=Kt)
    chk('K bound (Y subset)',ok)
    # (5) triple relative rank mod 3 (F = A-I): rank F[N[v]+X] - rank F[N[v]]
    N1=[v]+Nv; X3=list(dict.fromkeys(Xx+Xxp+Xy))
    r0=rank_mod(F[np.ix_(N1,N1)]); r1=rank_mod(F[np.ix_(N1+X3,N1+X3)])
    r2=rank_mod(F[np.ix_(N1+Xx+Xxp,N1+Xx+Xxp)])
    ranks.append((r1-r0,r2-r0,len(X3)))
print({k:tuple(v) for k,v in viol.items()})
print('(triple rel rank, pair rel rank, #vertices)',sorted(set(ranks)))
