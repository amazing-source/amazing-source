import sys, numpy as np, itertools
sys.path.insert(0,'/home/user/amazing-source/srg-asymmetry/scripts')
from three_seven_243 import bvls
A=bvls().astype(np.int64); n=len(A); p=3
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
v=0; Nv=[u for u in range(n) if A[v,u]]; D2=[u for u in range(n) if u!=v and not A[v,u]]
print(len(Nv),len(D2))
# candidate Gram forms: F=a*A+b*I+c*J, find which gives Schur complement of the closed form
I=np.eye(n,dtype=np.int64); J=np.ones((n,n),dtype=np.int64)
M=np.zeros((len(D2),22),dtype=np.int64); idx={u:i for i,u in enumerate(D2)}
for j,P in enumerate(Nv):
    for u in D2:
        if A[P,u]: M[idx[u],j]=1
# mate involution on Nv
Bm=np.zeros((22,22),dtype=np.int64)
for j,P in enumerate(Nv):
    for j2,Q in enumerate(Nv):
        if A[P,Q]: Bm[j,j2]=1
A2=A[np.ix_(D2,D2)]
for (a,b,c) in itertools.product([1,2],[0,1,2],[0,1,2]):
    F=(a*A+b*I+c*J)%3
    N1=[v]+Nv
    FNN=F[np.ix_(N1,N1)]
    rk=rank_mod(FNN)
    print((a,b,c),'rank F_NN',rk,'/23','global rank',rank_mod(F))
