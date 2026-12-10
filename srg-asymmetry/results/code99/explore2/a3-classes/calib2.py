"""BvLS srg(243,22,1,2), p=3: global Jordan classes of L_s (-5), L_r (4); local (vertex 0) Jordan classes of
L_{-5}(v) = Z^D2 ∩ V ∩ ker(A2+5I), L_4(v) = Z^D2 ∩ V ∩ ker(A2-4I)."""
import sys, numpy as np, flint
sys.path.insert(0,'.'); sys.path.insert(0,'/home/user/amazing-source/srg-asymmetry/scripts')
from jordan import jordan
from three_seven_243 import bvls
A=bvls().astype(np.int64); n=len(A); p=3
def kernel(K, c=1000):
    K=np.array(K,dtype=object); q,nn=K.shape
    rows=[[int(c*K[j,i]) for j in range(q)]+[1 if t==i else 0 for t in range(nn)] for i in range(nn)]
    R=flint.fmpz_mat(rows).lll()
    out=[]
    for r in R.tolist():
        if all(int(x)==0 for x in r[:q]): out.append([int(x) for x in r[q:]])
    return out
def gram(L): 
    X=np.array(L,dtype=object); return (X@X.T).tolist()
def report(name,L):
    G=gram(L); d=flint.fmpz_mat(G).det(); v=0; x=abs(int(d))
    while x%p==0: x//=p; v+=1
    print(name,'rank',len(L),'v3(det)=',v,'unit det class mod 3 =',(1 if (int(d)//p**v)%3==1 else -1),'| Jordan',jordan(G,p),flush=True)
I=np.eye(n,dtype=np.int64)
Ls=kernel(A+5*I); Lr=kernel(A-4*I)
report('global L_s(-5)',Ls); report('global L_r(4)',Lr)
v=0; Nv=[u for u in range(n) if A[v,u]]; D2=[u for u in range(n) if u!=v and not A[v,u]]
idx={u:i for i,u in enumerate(D2)}; A2=A[np.ix_(D2,D2)]
M=np.zeros((len(D2),len(Nv)),dtype=np.int64)
for j,P in enumerate(Nv):
    for u in D2:
        if A[P,u]: M[idx[u],j]=1
d=len(D2); I2=np.eye(d,dtype=np.int64)
Lm5=kernel(np.vstack([M.T,A2+5*I2])); L4=kernel(np.vstack([M.T,A2-4*I2]))
report('local L_-5(v)',Lm5); report('local L_4(v)',L4)
